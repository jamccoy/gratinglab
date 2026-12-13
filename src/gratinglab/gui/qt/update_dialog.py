"""The Check for Updates dialog, opened from the Help menu.

It runs one check (:func:`gratinglab.gui.updates.check`) while the user
waits, then says what it found: up to date, a newer version with the command
that installs it, or that PyPI could not be reached. It installs nothing.
Called by :func:`gratinglab.gui.qt.help_menu.install_help_menu`.
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
)

from .. import updates

__all__ = ["UpdateDialog", "check_for_updates", "summary"]


def summary(result: updates.UpdateCheck) -> tuple[str, bool]:
    """The dialog's message, and whether to offer the upgrade command.

    Plain text apart from the changelog link, so the wording can be
    asserted without opening a dialog.
    """
    mine = result.installed
    if result.error is not None:
        return (f"Could not reach PyPI to check for updates ({result.error}).\n\n"
                f"You have gratinglab {mine}."), False
    if result.newer:
        return (f"gratinglab {result.latest} is available. You have {mine}.\n\n"
                "To upgrade, close every gratinglab window and run:"), True
    if updates.parse_version(mine) == updates.parse_version(result.latest or ""):
        return f"You have the latest version, gratinglab {mine}.", False
    # A development copy, or a version string either side cannot be read:
    # report both rather than guess which is newer.
    return (f"You have gratinglab {mine}; the newest on PyPI is {result.latest}.\n\n"
            "To install the PyPI release, close every gratinglab window and run:"), True


class UpdateDialog(QDialog):
    """Shows one :class:`~gratinglab.gui.updates.UpdateCheck`."""

    def __init__(self, result: updates.UpdateCheck, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Check for Updates")
        self.setMinimumWidth(420)
        self.result = result
        text, offer = summary(result)

        layout = QVBoxLayout(self)
        self.message = QLabel(text)
        self.message.setWordWrap(True)
        layout.addWidget(self.message)

        self.command = None
        self.copy_button = None
        if offer:
            row = QHBoxLayout()
            self.command = QLineEdit(result.command)
            self.command.setReadOnly(True)
            self.command.setCursorPosition(0)
            self.command.setMinimumWidth(460)
            row.addWidget(self.command)
            self.copy_button = QPushButton("Copy")
            self.copy_button.clicked.connect(self.copy_command)
            row.addWidget(self.copy_button)
            layout.addLayout(row)

        # The changelog says what a release changed, which is no help when
        # the check could not say which release there is.
        if result.error is None:
            changes = QLabel(
                f'<a href="{updates.CHANGELOG}">What changed, in the changelog</a>'
            )
            changes.setOpenExternalLinks(True)
            changes.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
            layout.addWidget(changes)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def copy_command(self) -> None:
        QGuiApplication.clipboard().setText(self.result.command)
        self.copy_button.setText("Copied")


def check_for_updates(parent=None, fetch=None) -> UpdateDialog:
    """Run the check with a busy cursor, then show its answer.

    ``fetch`` is for tests; the default asks PyPI. The dialog is returned,
    and parented to ``parent`` so it is not collected while open.
    """
    from ... import __version__

    QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
    try:
        if fetch is None:
            result = updates.check(__version__)
        else:
            result = updates.check(__version__, fetch)
    finally:
        QApplication.restoreOverrideCursor()
    dialog = UpdateDialog(result, parent)
    dialog.show()
    return dialog
