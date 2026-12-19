"""A "new version available" line for scripts and notebooks, once per release.

:func:`notify` runs on the first :func:`gratinglab.solvers.get_solver` call in
a process, which ``solve`` and ``sweep`` both go through; importing the
package does nothing. It never waits on the network. It prints what an
EARLIER run learned, read from ``~/.gratinglab/update-check.json`` (beside the
materials library), and when that answer is a day old or missing it asks
PyPI from a daemon thread and writes the reply for the next run. So the first
run never prints, and a run that ends before PyPI answers loses nothing.

The line is printed once for each release: the first run that knows of a
newer one says so, and every run after that is quiet until PyPI lists
another. Someone who has seen it once and chosen not to upgrade is not told
again about the same release.

State, all in that one JSON file:

``checked``   when a request was last CLAIMED, written before it is made, so
              an offline machine, or a hundred cluster jobs starting at once,
              ask once a day rather than once each
``latest``    the newest release PyPI reported, or absent
``announced`` the release the line was last printed for

Off when ``GRATINGLAB_NO_UPDATE_CHECK`` is set to anything but an empty
string, 0, false, no or off; when ``CI`` is set; and for the rest of the
process after :func:`disable`, which the GUI windows call because they have
Help > Check for Updates instead (:mod:`gratinglab.gui.updates`, which
re-exports :data:`PYPI_JSON`, :func:`parse_version` and :func:`fetch_latest`
from here). Every failure is silent: this is a courtesy, never a reason for a
calculation to fail. No GUI toolkit is imported here.
"""

from __future__ import annotations

import json
import os
import re
import sys
import threading
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import IO

__all__ = [
    "PYPI_JSON",
    "OFF_VARIABLE",
    "disable",
    "enabled",
    "fetch_latest",
    "notice",
    "notify",
    "parse_version",
    "state_path",
]

#: Where PyPI publishes the project's metadata; ``info.version`` is the
#: newest release that is not a pre-release.
PYPI_JSON = "https://pypi.org/pypi/gratinglab/json"

#: The default wait for PyPI, used by Help > Check for Updates, where the
#: user is watching and a dead network should say so quickly.
TIMEOUT_S = 5.0

#: The wait for the background request. Shorter, since nobody is watching
#: and a daemon thread still holding a socket at exit helps nobody.
NOTICE_TIMEOUT_S = 3.0

#: How often PyPI is asked, at most.
INTERVAL_S = 24 * 60 * 60

#: Set to anything truthy to turn off both the line and the request.
OFF_VARIABLE = "GRATINGLAB_NO_UPDATE_CHECK"

_FALSE = {"", "0", "false", "no", "off"}

# Whether this process has already run notify() or been told not to.
_done = False


def parse_version(text: str) -> tuple[int, ...] | None:
    """The numeric release of a version string, ``"0.5.4"`` to ``(0, 5, 4)``.

    Only a plain dotted release is read. Anything else (a pre-release, a
    local version) returns None, which callers treat as "cannot compare"
    rather than guessing an order.
    """
    match = re.fullmatch(r"\s*v?(\d+(?:\.\d+)*)\s*", text)
    if match is None:
        return None
    parts = [int(p) for p in match.group(1).split(".")]
    # 0.6 and 0.6.0 are the same release.
    while len(parts) > 1 and parts[-1] == 0:
        parts.pop()
    return tuple(parts)


def fetch_latest(timeout: float = TIMEOUT_S) -> str:
    """The newest version PyPI lists. Raises on any network or format fault."""
    import urllib.request

    from . import __version__

    request = urllib.request.Request(
        PYPI_JSON, headers={"User-Agent": f"gratinglab/{__version__}"}
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        data = json.load(response)
    return str(data["info"]["version"])


def disable() -> None:
    """Turn the notice and its request off for the rest of this process."""
    global _done
    _done = True


def enabled(env: Mapping[str, str] | None = None) -> bool:
    """False when the off variable says so, or when running under CI."""
    env = os.environ if env is None else env
    if env.get(OFF_VARIABLE, "").strip().lower() not in _FALSE:
        return False
    return not env.get("CI")


def state_path() -> Path:
    """``~/.gratinglab/update-check.json``, beside the materials library."""
    return Path.home() / ".gratinglab" / "update-check.json"


def notice(state: Mapping, installed: str) -> str | None:
    """The text to print, or None: only for a newer release not yet announced."""
    latest = state.get("latest")
    if not isinstance(latest, str):
        return None
    mine, theirs = parse_version(installed), parse_version(latest)
    if mine is None or theirs is None or theirs <= mine:
        return None
    if latest == state.get("announced"):
        return None
    return (
        f"gratinglab {latest} is available (you have {installed}): "
        "pip install --upgrade gratinglab\n"
        f"(set {OFF_VARIABLE}=1 to stop these notices)\n"
    )


def notify() -> None:
    """Print a waiting notice and refresh the answer, once per process."""
    global _done
    if _done:
        return
    _done = True
    if not enabled():
        return
    from . import __version__

    try:
        _run(state_path(), __version__, time.time(), sys.stderr,
             lambda: fetch_latest(NOTICE_TIMEOUT_S), _in_daemon_thread)
    except Exception:  # noqa: BLE001 -- a courtesy must never break a solve
        pass


def _run(
    path: Path,
    installed: str,
    now: float,
    stream: IO[str] | None,
    fetch: Callable[[], str],
    spawn: Callable[[Callable[[], None]], None],
) -> None:
    """One pass, with every outside thing passed in so tests need none."""
    state = _read(path)
    changed = False
    message = notice(state, installed)
    if message is not None and stream is not None:
        try:
            stream.write(message)
            stream.flush()
        except Exception:  # noqa: BLE001 -- a closed or missing stderr
            pass
        else:
            state["announced"] = state["latest"]
            changed = True
    due = now - _number(state.get("checked")) >= INTERVAL_S
    if due:
        # Claimed before asking, so a request that never returns still
        # counts as today's.
        state["checked"] = now
        changed = True
    if changed and not _write(path, state):
        return  # cannot record a claim, so do not make the request
    if due:
        spawn(lambda: _refresh(path, fetch))


def _refresh(path: Path, fetch: Callable[[], str]) -> None:
    """Ask PyPI and record the answer, keeping whatever else the file holds."""
    try:
        latest = fetch()
        state = _read(path)
        state["latest"] = latest
        _write(path, state)
    except Exception:  # noqa: BLE001 -- offline, or PyPI unreadable
        pass


def _in_daemon_thread(work: Callable[[], None]) -> None:
    threading.Thread(target=work, name="gratinglab-update-check", daemon=True).start()


def _number(value: object) -> float:
    """A stored time, or 0 (long ago) when it is missing or not a number."""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    return 0.0


def _read(path: Path) -> dict:
    """The stored state, or empty when the file is missing or corrupt."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _write(path: Path, state: Mapping) -> bool:
    """Replace the file whole, so a reader never sees half of it."""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(f"{path.name}.{os.getpid()}.tmp")
        temporary.write_text(json.dumps(dict(state)), encoding="utf-8")
        os.replace(temporary, path)
    except OSError:
        return False
    return True
