"""The once-per-release new-version notice, with no network, clock or home of its own.

Every case drives :func:`gratinglab.updates._run` with its own file, clock,
stream, fetch and spawn, or :func:`notify` with the environment and file
patched, so nothing here reads the real ``~/.gratinglab`` or asks PyPI. The
suite as a whole runs with the off variable set (``conftest.py``).
"""

import io
import json

import pytest

from gratinglab import updates
from gratinglab.gui import updates as gui_updates

DAY = updates.INTERVAL_S
NOW = 1_800_000_000.0


def run(path, *, now=NOW, installed="0.5.6", stream=None, fetch=None, spawned=None):
    """One pass. The fetch runs at once, unless ``spawned`` collects it."""
    stream = io.StringIO() if stream is None else stream
    fetch = (lambda: "0.6.0") if fetch is None else fetch
    spawn = (lambda work: work()) if spawned is None else spawned.append
    updates._run(path, installed, now, stream, fetch, spawn)
    return stream.getvalue() if isinstance(stream, io.StringIO) else None


def state(path):
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture
def path(tmp_path):
    return tmp_path / "home" / ".gratinglab" / "update-check.json"


class TestTheFirstRun:
    def test_prints_nothing_and_records_the_answer(self, path):
        assert run(path) == ""
        assert state(path) == {"checked": NOW, "latest": "0.6.0"}

    def test_claims_the_request_before_making_it(self, path):
        spawned = []
        run(path, spawned=spawned)
        assert state(path) == {"checked": NOW}
        assert len(spawned) == 1


class TestTheNextRun:
    def test_prints_the_notice_from_the_earlier_answer(self, path):
        run(path)
        out = run(path, now=NOW + 60)
        assert out == (
            "gratinglab 0.6.0 is available (you have 0.5.6): "
            "pip install --upgrade gratinglab\n"
            "(set GRATINGLAB_NO_UPDATE_CHECK=1 to stop these notices)\n"
        )
        assert state(path)["announced"] == "0.6.0"

    def test_once_per_release(self, path):
        """Told once about 0.6.0, then quiet for days, until 0.6.1 is out."""
        run(path)
        assert run(path, now=NOW + 60) != ""
        assert run(path, now=NOW + 120) == ""
        assert run(path, now=NOW + 3 * DAY) == ""
        assert run(path, now=NOW + 4 * DAY, fetch=lambda: "0.6.1") == ""
        assert "gratinglab 0.6.1 is available" in run(path, now=NOW + 4 * DAY + 60)
        assert run(path, now=NOW + 5 * DAY + 60, fetch=lambda: "0.6.1") == ""

    def test_an_older_announcement_does_not_silence_a_newer_release(self, path):
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps({"checked": NOW, "latest": "0.6.1",
                                    "announced": "0.6.0"}), encoding="utf-8")
        assert "0.6.1" in run(path, now=NOW + 60)

    def test_asks_again_only_after_a_day(self, path):
        run(path)
        spawned = []
        run(path, now=NOW + DAY - 1, spawned=spawned)
        assert spawned == []
        run(path, now=NOW + DAY, spawned=spawned)
        assert len(spawned) == 1
        assert state(path)["checked"] == NOW + DAY

    def test_a_failed_request_still_counts_as_today(self, path):
        """An offline machine, or many jobs at once, ask once a day."""
        def offline():
            raise OSError("no network")
        run(path, fetch=offline)
        spawned = []
        run(path, now=NOW + 60, spawned=spawned)
        assert spawned == []
        assert state(path) == {"checked": NOW}


class TestWhatIsNotAnnounced:
    @pytest.mark.parametrize("latest", ["0.5.6", "0.5.5", "0.6.0rc1", None, 7])
    def test_only_a_newer_readable_release(self, path, latest):
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps({"checked": NOW, "latest": latest}), encoding="utf-8")
        assert run(path, now=NOW + 60) == ""

    def test_a_development_copy_ahead_of_pypi(self, path):
        run(path)
        assert run(path, now=NOW + 60, installed="0.7.0") == ""

    def test_an_upgrade_stops_it(self, path):
        run(path)
        assert run(path, now=NOW + 60, installed="0.6.0") == ""


class TestFailuresAreSilent:
    def test_a_corrupt_file_is_started_again(self, path):
        path.parent.mkdir(parents=True)
        path.write_text("{not json", encoding="utf-8")
        assert run(path) == ""
        assert state(path)["latest"] == "0.6.0"

    def test_a_file_holding_the_wrong_shape(self, path):
        path.parent.mkdir(parents=True)
        path.write_text('["checked"]', encoding="utf-8")
        run(path)
        assert state(path)["latest"] == "0.6.0"

    def test_an_unwritable_home_makes_no_request(self, tmp_path):
        blocker = tmp_path / "file"
        blocker.write_text("", encoding="utf-8")
        spawned = []
        run(blocker / "update-check.json", spawned=spawned)
        assert spawned == []

    def test_no_stderr_under_pythonw(self, path):
        run(path)
        updates._run(path, "0.5.6", NOW + 60, None, lambda: "0.6.0", lambda w: w())
        assert "announced" not in state(path)

    def test_a_stream_that_refuses_is_not_marked_as_told(self, path):
        class Closed(io.StringIO):
            def write(self, text):
                raise ValueError("I/O operation on closed file")
        run(path)
        run(path, now=NOW + 60, stream=Closed())
        assert "announced" not in state(path)


class TestTheSwitches:
    @pytest.mark.parametrize("value", ["", "0", "false", "No", " off "])
    def test_these_leave_it_on(self, value):
        assert updates.enabled({"GRATINGLAB_NO_UPDATE_CHECK": value})

    @pytest.mark.parametrize("value", ["1", "true", "yes", "anything"])
    def test_anything_else_turns_it_off(self, value):
        assert not updates.enabled({"GRATINGLAB_NO_UPDATE_CHECK": value})

    def test_off_under_ci(self):
        assert not updates.enabled({"CI": "true"})

    def test_on_with_neither(self):
        assert updates.enabled({})


class TestNotify:
    """The public entry point, with the environment and file patched."""

    @pytest.fixture
    def live(self, monkeypatch, path):
        monkeypatch.delenv("GRATINGLAB_NO_UPDATE_CHECK", raising=False)
        monkeypatch.delenv("CI", raising=False)
        monkeypatch.setattr(updates, "state_path", lambda: path)
        monkeypatch.setattr(updates, "_done", False)
        calls = []

        def fetch(timeout=updates.TIMEOUT_S):
            calls.append(timeout)
            return "99.0"
        monkeypatch.setattr(updates, "fetch_latest", fetch)
        monkeypatch.setattr(updates, "_in_daemon_thread", lambda work: work())
        return calls

    def test_asks_once_per_process_with_the_short_timeout(self, live, path):
        updates.notify()
        updates.notify()
        assert live == [updates.NOTICE_TIMEOUT_S]
        assert state(path)["latest"] == "99.0"

    def test_prints_on_a_later_process(self, live, path, monkeypatch, capsys):
        updates.notify()
        assert capsys.readouterr().err == ""
        state_now = state(path)
        state_now["checked"] = 0
        path.write_text(json.dumps(state_now), encoding="utf-8")
        monkeypatch.setattr(updates, "_done", False)
        updates.notify()
        assert "gratinglab 99.0 is available" in capsys.readouterr().err

    def test_disable_turns_it_off(self, live, path):
        updates.disable()
        updates.notify()
        assert live == []
        assert not path.exists()

    def test_the_off_variable_turns_it_off(self, live, path, monkeypatch):
        monkeypatch.setenv("GRATINGLAB_NO_UPDATE_CHECK", "1")
        updates.notify()
        assert live == []
        assert not path.exists()

    def test_get_solver_runs_it(self, monkeypatch):
        seen = []
        monkeypatch.setattr(updates, "notify", lambda: seen.append(True))
        from gratinglab.solvers import get_solver
        get_solver("scalar")
        assert seen == [True]

    def test_import_does_not(self):
        """In a fresh process, since this one has long since imported it."""
        import os
        import subprocess
        import sys
        from pathlib import Path

        code = (
            "import gratinglab, gratinglab.updates as u, sys;"
            "sys.exit(0 if not u._done else 1)"
        )
        # This tree's source, not whichever copy the interpreter has installed.
        env = dict(os.environ, PYTHONPATH=str(Path(updates.__file__).parents[1]))
        assert subprocess.run([sys.executable, "-c", code], env=env).returncode == 0


def test_the_help_menu_names_still_resolve():
    """gui.updates re-exports what moved, so Help > Check for Updates is unchanged."""
    assert gui_updates.parse_version is updates.parse_version
    assert gui_updates.fetch_latest is updates.fetch_latest
    assert gui_updates.PYPI_JSON == updates.PYPI_JSON
    assert updates.TIMEOUT_S == 5.0
