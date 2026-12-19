"""Console-script entry point.

The rest of the window lives in :mod:`gratinglab.gui.qt.main_window` and its
siblings. This module stays separate, and its PySide6 import stays deferred
into :func:`_require_qt`, so that ``import gratinglab.gui.app`` (and by
extension ``import gratinglab``) is safe on an install that never asked for
the ``gui`` extra. The rest of :mod:`gratinglab.gui.qt` has the same
property because it is imported only from this module or from a test that
has already guarded against PySide6 being absent.

Run with ``gratinglab-gui``.
"""

from __future__ import annotations

import sys

from . import exit_without_qt


def _require_qt():
    """Import PySide6 with an explanation instead of a traceback."""
    exit_without_qt()
    from PySide6.QtWidgets import QApplication

    return QApplication


def _bring_to_front(window) -> None:
    """Put the window in front on launch.

    There used to be an `osascript`/System Events fallback here, inherited
    from the Tk window. M10-H measured its effect and found none:

    ============================  =============  ==============
    Launched from                 with the hack  without it
    ============================  =============  ==============
    ``gratinglab.app``            front          front
    ``gratinglab-gui`` in a shell not front      not front
    ============================  =============  ==============

    The bundle brings the window forward. It carries a real
    `CFBundleIdentifier`, so macOS treats the process as an application
    named "gratinglab" instead of "python", and LaunchServices activates it.
    Launched from a bare shell, the process has no such identity and stays
    behind. The AppleScript does not bring it forward either, because driving
    System Events requires Accessibility permission, which the launching
    terminal has usually not been granted.

    The fallback was therefore a `subprocess.run` on every launch, wrapped in
    a bare `except`, which did nothing in the one case it was written for, and
    it has been removed. The supported way to bring the window forward when
    starting from a shell is to launch the bundle, which `tools/apps.py bundle`
    builds and the README describes.
    """
    window.raise_()
    window.activateWindow()


def main() -> int:
    """Console-script entry point."""
    # The windows have Help > Check for Updates, so no stderr notice
    # and no background request (gratinglab.updates).
    from ..updates import disable

    disable()
    QApplication = _require_qt()
    from .qt.main_window import MainWindow

    app = QApplication(sys.argv)
    from .qt.theming import install

    install(app)
    window = MainWindow()
    window.show()
    _bring_to_front(window)
    return app.exec()


def geometry_main() -> int:
    """Console-script entry point for ``gratinglab-geometry``.

    The geometry window alone. Its "Send to efficiency window" opens the
    efficiency window in the same process when it is used.
    """
    # The windows have Help > Check for Updates, so no stderr notice
    # and no background request (gratinglab.updates).
    from ..updates import disable

    disable()
    QApplication = _require_qt()
    from .qt.geometry_window import GeometryWindow
    from .qt.launcher import open_window
    from .launcher import mode

    app = QApplication(sys.argv)
    from .qt.theming import install

    install(app)
    # Through the launcher, so the window gets its Go menu and is the one
    # the efficiency window's Go menu finds, as from the chooser.
    window = open_window(mode("geometry"))
    assert isinstance(window, GeometryWindow)
    _bring_to_front(window)
    return app.exec()


def coatings_main() -> int:
    """Console-script entry point for ``gratinglab-coatings``.

    The coatings window alone. Its "Send to efficiency window" opens the
    efficiency window in the same process when it is used.
    """
    # The windows have Help > Check for Updates, so no stderr notice
    # and no background request (gratinglab.updates).
    from ..updates import disable

    disable()
    QApplication = _require_qt()
    from .launcher import mode
    from .qt.launcher import open_window

    app = QApplication(sys.argv)
    from .qt.theming import install

    install(app)
    # Through the launcher, for the Go menu, as `geometry_main` does.
    window = open_window(mode("coatings"))
    _bring_to_front(window)
    return app.exec()


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
