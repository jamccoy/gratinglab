"""Help > Check for Updates: what it reports, without touching the network.

Every check here passes its own fetch, so the suite never asks PyPI. The
pure half (:mod:`gratinglab.gui.updates`) is tested without Qt; the dialog's
tests need it and are skipped without it.
"""

import pytest

from gratinglab.gui import updates


def answering(version):
    return lambda: version


def failing(exc):
    def fetch():
        raise exc
    return fetch


class TestParseVersion:
    def test_reads_a_dotted_release(self):
        assert updates.parse_version("0.5.4") == (0, 5, 4)

    def test_trailing_zeros_are_the_same_release(self):
        assert updates.parse_version("0.6") == updates.parse_version("0.6.0")

    def test_a_leading_v_is_allowed(self):
        assert updates.parse_version("v1.2") == (1, 2)

    def test_compares_numerically_not_as_text(self):
        assert updates.parse_version("0.10.0") > updates.parse_version("0.9.9")

    @pytest.mark.parametrize("text", ["0.6.0rc1", "0.5.4+local", "", "latest"])
    def test_anything_else_is_unreadable(self, text):
        assert updates.parse_version(text) is None


class TestCheck:
    def test_a_newer_release_is_reported(self):
        result = updates.check("0.5.4", answering("0.6.0"), command="cmd")
        assert (result.latest, result.newer, result.error) == ("0.6.0", True, None)

    def test_the_same_release_is_not_newer(self):
        assert not updates.check("0.5.4", answering("0.5.4"), command="cmd").newer

    def test_an_older_published_release_is_not_newer(self):
        """A development copy ahead of PyPI must not be told to downgrade."""
        assert not updates.check("0.6.0", answering("0.5.4"), command="cmd").newer

    def test_an_unreadable_version_never_claims_an_update(self):
        assert not updates.check("0.5.4", answering("0.6.0rc1"), command="cmd").newer

    def test_a_failed_fetch_is_an_answer_not_an_exception(self):
        result = updates.check("0.5.4", failing(OSError("network down")), command="cmd")
        assert result.latest is None
        assert not result.newer
        assert result.error == "network down"

    def test_an_exception_with_no_message_is_named(self):
        result = updates.check("0.5.4", failing(KeyError()), command="cmd")
        assert result.error == "KeyError"


class TestUpgradeCommand:
    def test_names_the_running_python_quoted(self):
        command = updates.upgrade_command(r"C:\Program Files\py\python.exe", ["gui"])
        assert command == (
            r'"C:\Program Files\py\python.exe" -m pip install --upgrade "gratinglab[gui]"'
        )

    def test_no_extras_is_the_bare_package(self):
        assert updates.upgrade_command("python", []).endswith('--upgrade "gratinglab"')

    def test_the_default_includes_the_window_extras(self):
        command = updates.upgrade_command()
        assert "gratinglab[gui,metrology" in command


pytest.importorskip("PySide6", reason='Qt not installed; pip install -e ".[dev,gui]"')


@pytest.mark.gui
class TestDialog:
    def run(self, qtbot, fetch):
        from gratinglab.gui.qt.update_dialog import check_for_updates

        dialog = check_for_updates(None, fetch)
        qtbot.addWidget(dialog)
        return dialog

    def test_newer_offers_the_command_and_copies_it(self, qtbot):
        from PySide6.QtGui import QGuiApplication

        from gratinglab import __version__

        dialog = self.run(qtbot, answering("999.0"))
        assert "gratinglab 999.0 is available" in dialog.message.text()
        assert __version__ in dialog.message.text()
        assert dialog.command.text() == dialog.result.command
        dialog.copy_button.click()
        assert QGuiApplication.clipboard().text() == dialog.result.command

    def test_up_to_date_offers_no_command(self, qtbot):
        from gratinglab import __version__

        dialog = self.run(qtbot, answering(__version__))
        assert "latest version" in dialog.message.text()
        assert dialog.command is None

    def test_unreachable_says_so(self, qtbot):
        dialog = self.run(qtbot, failing(OSError("timed out")))
        assert "Could not reach PyPI" in dialog.message.text()
        assert "timed out" in dialog.message.text()
        assert dialog.command is None

    def test_a_copy_ahead_of_pypi_reports_both_versions(self, qtbot):
        dialog = self.run(qtbot, answering("0.0.1"))
        assert "the newest on PyPI is 0.0.1" in dialog.message.text()
        assert dialog.command is not None

    def test_the_help_menu_item_runs_it(self, qtbot, monkeypatch):
        from gratinglab.gui.qt import update_dialog
        from gratinglab.gui.qt.help_menu import UPDATES_LABEL
        from gratinglab.gui.qt.main_window import MainWindow

        calls = []
        monkeypatch.setattr(update_dialog, "check_for_updates",
                            lambda parent: calls.append(parent) or "dialog")
        window = MainWindow()
        qtbot.addWidget(window)
        action = next(a for a in window._help_menu.actions() if a.text() == UPDATES_LABEL)
        action.trigger()
        assert calls == [window]
        assert window._gratinglab_update_dialog == "dialog"
