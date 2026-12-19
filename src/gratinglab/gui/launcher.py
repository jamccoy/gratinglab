"""One way in: the chooser that asks which window you want.

The package has always held both halves -- `gratinglab.metrology` measures a
scan and the solvers compute an efficiency from the result -- but the desktop
layer shipped them as two console scripts and so two application bundles, one
of them still named after the repository the metrology was merged from. The
code was one package and the Dock said otherwise, which cost a user who knew
the project well twenty minutes looking for the AFM window inside the
efficiency one.

This module is that single front door. It is deliberately thin: it owns the
list of windows and nothing else, and each window is named as a
``"module:attribute"`` string that is imported only once chosen, so starting
the chooser does not pay for both windows.

Like :mod:`gratinglab.gui.app`, its PySide6 import is deferred into
:func:`_require_qt`, which keeps this module importable on an install that
never asked for the ``gui`` extra. The widget lives in
:mod:`gratinglab.gui.qt.launcher`, because only ``gui/qt`` may touch a
toolkit and a test enforces it.

Run with ``gratinglab-app``. The two direct scripts still work and are
unchanged, for a shortcut or a habit.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass

from . import exit_without_qt

__all__ = ["Mode", "MODES", "mode", "main"]


@dataclass(frozen=True)
class Mode:
    """One window the chooser can open.

    ``window`` is a ``"module:attribute"`` path rather than the class itself,
    so this module stays free of Qt and of the cost of importing either
    window. ``script`` is the console script that opens the same window
    directly, which the chooser shows so that a reader learns the shortcut.

    ``summary`` is the clause the chooser's opening sentence uses for this
    window, lower case and without a full stop; the sentence joins every
    window's, so a new one joins it too, and one without a summary is left
    out of it. ``help`` names, as
    ``"module:function"``, the function returning this window's Help pages:
    groups of ``(label, page)`` pairs, which the Help menu shows as one
    submenu titled ``title``. Empty means the window has no pages yet.
    """

    key: str
    title: str
    blurb: str
    window: str
    script: str
    summary: str = ""
    help: str = ""

    def help_groups(self) -> tuple:
        """This window's Help pages, imported only when asked for."""
        if not self.help:
            return ()
        from importlib import import_module

        module_name, _, attribute = self.help.partition(":")
        return tuple(getattr(import_module(module_name), attribute)())


#: The metrology window comes first because it is the half in regular use.
#: The geometry window sits between it and the efficiency window, in the
#: order the work goes.
#: Adding a third window is one entry here and nothing else: the chooser's
#: card and sentence, the Go menu and the Help submenu are all built from it.
MODES = (
    Mode(
        key="metrology",
        title="Measure a scan",
        blurb="Import an AFM scan, fit a blaze angle to every groove with "
              "row-group statistics, and average the grooves into a boundary "
              "profile to export.",
        window="gratinglab.metrology.gui.qt.main_window:MainWindow",
        script="gratinglab-metrology-gui",
        summary="measure a grating's grooves from an AFM scan",
        help="gratinglab.gui.docs:wiki_help_groups",
    ),
    # Between the two: a groove measured in the first is looked at here, and
    # a geometry settled here is sent on to the third. No help of its own,
    # since its tab is the efficiency window's and so are the pages.
    Mode(
        key="geometry",
        title="Explore a geometry",
        blurb="Turn a grating and its beams over in 3D, with the "
              "cross-section and every order's sin β, without solving "
              "anything. Send the geometry to the efficiency window when "
              "it is settled.",
        window="gratinglab.gui.qt.geometry_window:GeometryWindow",
        script="gratinglab-geometry",
        summary="look at its geometry",
    ),
    # Before the solvers, in the order the work goes: what the coating does
    # as a flat mirror decides how it is modelled on the grating. No help of
    # its own; the mirror page is among the efficiency window's.
    Mode(
        key="coatings",
        title="Design a coating",
        blurb="Name a material and see its index, build a stack of layers, "
              "and reflect it as a flat mirror to see how deep the light "
              "goes. Send the stack to the efficiency window when it is "
              "settled.",
        window="gratinglab.gui.qt.coatings_window:CoatingsWindow",
        script="gratinglab-coatings",
        summary="design its coating",
    ),
    Mode(
        key="efficiency",
        title="Compute efficiency",
        blurb="Set the grating and the illumination, solve with the scalar, "
              "RCWA, C-method and integral solvers, and compare their "
              "results.",
        window="gratinglab.gui.qt.main_window:MainWindow",
        script="gratinglab-gui",
        summary="compute its diffraction efficiency",
        help="gratinglab.gui.docs:help_groups",
    ),
)


def mode(key: str) -> Mode:
    """One mode by key. Raises KeyError, since a missing key is a typo."""
    for candidate in MODES:
        if candidate.key == key:
            return candidate
    raise KeyError(f"no such mode {key!r}; have {[m.key for m in MODES]}")


def _require_qt():
    """Import PySide6 with an explanation instead of a traceback."""
    exit_without_qt()
    from PySide6.QtWidgets import QApplication

    return QApplication


def main(argv=None) -> int:
    """Console-script entry point for ``gratinglab-app``."""
    # The windows have Help > Check for Updates, so no stderr notice
    # and no background request (gratinglab.updates).
    from ..updates import disable

    disable()
    QApplication = _require_qt()
    from .qt.launcher import show_chooser

    app = QApplication.instance() or QApplication(list(argv or sys.argv))
    # Fusion for the same reason the metrology window asks for it: the native
    # macOS style gives a QFormLayout row heights this layout does not expect.
    # `install` sets it, and applies the saved theme to both windows.
    from .qt.theming import install

    install(app)

    # show_chooser, not LauncherWindow(), so that "Main Menu" in either
    # window brings this same chooser back instead of a second copy.
    show_chooser()
    return app.exec()


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
