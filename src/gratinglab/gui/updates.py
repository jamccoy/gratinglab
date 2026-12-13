"""Whether a newer gratinglab is on PyPI, and the command that installs it.

Called by Help > Check for Updates (:mod:`gratinglab.gui.qt.update_dialog`),
and only when the user picks it: nothing here runs at startup. It reads
PyPI's JSON for the project and writes nothing. The upgrade itself is left to
the user, as a command for the Python that is running this window, so the
same answer works for a venv, the desktop install and a macOS bundle.

No Qt here, so every case can be tested without a display or a network:
:func:`check` takes the fetch as an argument.
"""

from __future__ import annotations

import importlib.util
import json
import re
import sys
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass

from .docs import REPOSITORY

__all__ = [
    "PYPI_JSON",
    "CHANGELOG",
    "UpdateCheck",
    "check",
    "fetch_latest",
    "parse_version",
    "upgrade_command",
]

#: Where PyPI publishes the project's metadata; ``info.version`` is the
#: newest release that is not a pre-release.
PYPI_JSON = "https://pypi.org/pypi/gratinglab/json"

#: What changed between versions, linked from the dialog.
CHANGELOG = f"{REPOSITORY}/blob/master/CHANGELOG.md"

#: Seconds to wait for PyPI. The check runs while the user waits on it, so a
#: dead network should say so quickly rather than hang the window.
TIMEOUT_S = 5.0


@dataclass(frozen=True, slots=True)
class UpdateCheck:
    """The outcome of one check, everything the dialog needs to say.

    ``latest`` is None when PyPI could not be reached or answered with
    something unreadable; ``error`` then says why. ``newer`` is True only
    when both versions parsed and the published one is higher, so an
    unreadable version never claims an update exists.
    """

    installed: str
    latest: str | None
    newer: bool
    command: str
    error: str | None = None


def parse_version(text: str) -> tuple[int, ...] | None:
    """The numeric release of a version string, ``"0.5.4"`` to ``(0, 5, 4)``.

    Only a plain dotted release is read. Anything else (a pre-release, a
    local version) returns None, which :func:`check` treats as "cannot
    compare" rather than guessing an order.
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
    from .. import __version__

    request = urllib.request.Request(
        PYPI_JSON, headers={"User-Agent": f"gratinglab/{__version__}"}
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        data = json.load(response)
    return str(data["info"]["version"])


def _installed_extras() -> list[str]:
    """The extras worth naming in the command, judged by what imports.

    The window is running, so ``gui`` is there. ``metrology`` needs only
    matplotlib, which ``gui`` brings. ``refractiveindex`` is named only when
    PyYAML is installed, so the command never adds a dependency the user
    did not have.
    """
    extras = ["gui", "metrology"]
    if importlib.util.find_spec("yaml") is not None:
        extras.append("refractiveindex")
    return extras


def upgrade_command(executable: str | None = None, extras: list[str] | None = None) -> str:
    """The pip command that upgrades this install, for the Python running it.

    The interpreter is named by its full path, quoted, so the command
    upgrades the environment the window runs from and not whichever Python
    is first on the PATH.
    """
    executable = sys.executable if executable is None else executable
    extras = _installed_extras() if extras is None else extras
    spec = f"gratinglab[{','.join(extras)}]" if extras else "gratinglab"
    return f'"{executable}" -m pip install --upgrade "{spec}"'


def check(
    installed: str,
    fetch: Callable[[], str] = fetch_latest,
    command: str | None = None,
) -> UpdateCheck:
    """Ask ``fetch`` for the newest version and compare it with ``installed``.

    Never raises: a failed fetch is reported in ``error``, since the user
    asked a question and an exception would answer none of it.
    """
    command = upgrade_command() if command is None else command
    try:
        latest = fetch()
    except Exception as exc:  # noqa: BLE001 -- any failure is the answer "could not check"
        reason = str(exc).strip() or type(exc).__name__
        return UpdateCheck(installed, None, False, command, error=reason)
    mine, theirs = parse_version(installed), parse_version(latest)
    newer = mine is not None and theirs is not None and theirs > mine
    return UpdateCheck(installed, latest, newer, command)
