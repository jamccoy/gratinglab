"""The Help menu, now in every window rather than only the efficiency one.

The pages the menu shows are the project's normative documents: the angle
conventions every reported number is in, and one page per solver. They were
reachable only from the efficiency window, which left the AFM window -- the
half in regular use, and the one whose own analysis `theory/metrology.md`
describes -- with no route to any of them.

What each page says is tested in `test_gui_docs.py` and `test_gui_qt.py`;
what is asserted here is only that every window offers them, and that nothing
has to know which window it is in to do so.
"""

import pytest

from gratinglab.gui.docs import general_pages, theory_pages
from gratinglab.gui.richtext import menu_label

pytest.importorskip(
    "PySide6", reason='Qt not installed; pip install -e ".[dev,gui]"'
)

from gratinglab.gui.qt.help_menu import HELP_MENU_TITLE  # noqa: E402

#: Every window that carries a menu bar, as "module:attribute".
WINDOWS = {
    "efficiency": "gratinglab.gui.qt.main_window:MainWindow",
    "metrology": "gratinglab.metrology.gui.qt.main_window:MainWindow",
}


def labels_of(menu, *, separators=False):
    return [
        action.text()
        for action in menu.actions()
        if separators or not action.isSeparator()
    ]


def page_labels(window, key):
    """Every page entry in one section's submenu."""
    return labels_of(window._gratinglab_help_sections[key])


def page_action(window, key, label):
    return next(a for a in window._gratinglab_help_sections[key].actions()
                if a.text() == label)


@pytest.mark.gui
class TestEveryWindowOffersIt:
    @pytest.fixture(params=sorted(WINDOWS), ids=sorted(WINDOWS))
    def window(self, request, qtbot):
        from importlib import import_module

        module_name, _, attribute = WINDOWS[request.param].partition(":")
        window = getattr(import_module(module_name), attribute)()
        qtbot.addWidget(window)
        yield window
        window.close()

    def test_the_menu_bar_carries_help_last(self, window):
        """Last, so the bar reads the same way in both: View, then Help."""
        titles = [action.text() for action in window._menu_bar.actions()]
        assert titles[-1] == HELP_MENU_TITLE
        assert "&View" in titles

    def test_about_comes_first(self, window):
        assert labels_of(window._help_menu)[0] == "About gratinglab"

    def test_check_for_updates_follows_about(self, window):
        from gratinglab.gui.qt.help_menu import UPDATES_LABEL

        assert labels_of(window._help_menu, separators=True)[:2] == [
            "About gratinglab", UPDATES_LABEL]

    def test_the_store_pages_follow_the_update_check(self, window, monkeypatch):
        """The mobile app's two store pages, right under Check for
        Updates, each opening its own URL in the browser."""
        from PySide6.QtGui import QDesktopServices

        from gratinglab.gui.docs import MOBILE_APPS

        top = [a for a in window._help_menu.actions() if not a.isSeparator()]
        assert [a.text() for a in top[2:4]] == [label for label, _ in MOBILE_APPS]
        opened = []
        monkeypatch.setattr(QDesktopServices, "openUrl",
                            lambda url: opened.append(url.toString()))
        for action in top[2:4]:
            action.trigger()
        assert opened == [url for _, url in MOBILE_APPS]

    def test_every_page_is_listed(self, window):
        """The same pages in both windows: the menu is built from
        `gratinglab.gui.docs`, so a page added there appears in both at once
        and neither window holds its own list."""
        shown = page_labels(window, "efficiency")
        for page in (*general_pages(), *theory_pages()):
            assert any(menu_label(page.title) in label for label in shown), page.title

    def test_after_about_comes_one_submenu_per_section(self, window):
        """Titled as the chooser titles each window, in its order, so a
        section added to MODES brings its pages to every window's Help."""
        from gratinglab.gui.launcher import MODES

        sections = window._gratinglab_help_sections
        # A window with no pages of its own, like the geometry window,
        # adds no section.
        assert list(sections) == [m.key for m in MODES if m.help]
        submenus = [a.menu() for a in window._help_menu.actions() if a.menu()]
        assert [m.title() for m in submenus] == [menu_label(m.title) for m in MODES if m.help]

    def test_the_metrology_wiki_is_in_help_too(self, window):
        """It was only in the AFM window's Wiki tab, so the efficiency window
        and the chooser had no way to it."""
        from gratinglab.metrology.wiki import pages

        shown = page_labels(window, "metrology")
        assert shown == [menu_label(page.title) for page in pages()]

    def test_about_reports_the_real_version(self, window, monkeypatch):
        from gratinglab import __version__

        seen = {}
        monkeypatch.setattr(
            "PySide6.QtWidgets.QMessageBox.about",
            lambda parent, title, text: seen.update(title=title, text=text),
        )
        window._help_menu.actions()[0].trigger()
        assert seen["title"] == "About gratinglab"
        assert __version__ in seen["text"]

    def test_about_credits_the_authors_and_dates_the_release(self, window, monkeypatch):
        """The wording is tested headlessly in `test_gui_provenance.py`; what
        this checks is that the window hands the date over at all, which is
        the one thing a caller can get wrong."""
        from gratinglab import __version_date__
        from gratinglab.gui.provenance import AUTHORS

        seen = {}
        monkeypatch.setattr(
            "PySide6.QtWidgets.QMessageBox.about",
            lambda parent, title, text: seen.update(text=text),
        )
        window._help_menu.actions()[0].trigger()
        assert all(author in seen["text"] for author in AUTHORS)
        assert __version_date__ in seen["text"]


@pytest.mark.gui
class TestOpeningAPageFromTheAfmWindow:
    """The route that did not exist, driven end to end.

    One window and one page rather than the full matrix: the viewer itself is
    tested in `test_gui_qt.py`, and what is new here is that the AFM window
    can reach it at all.
    """

    def test_the_conventions_page_opens(self, qtbot):
        from gratinglab.gui.qt.theory_viewer import TheoryViewer
        from gratinglab.metrology.gui.qt.main_window import MainWindow

        window = MainWindow()
        qtbot.addWidget(window)
        try:
            page_action(window, "efficiency", menu_label(general_pages()[0].title)).trigger()

            viewers = window.findChildren(TheoryViewer)
            assert len(viewers) == 1, "the menu entry opened no page"
            qtbot.addWidget(viewers[0])
            assert viewers[0].isVisible()
        finally:
            window.close()


@pytest.mark.gui
class TestOpeningAWikiPageFromTheEfficiencyWindow:
    """The other way round: an AFM page, from the window that never had one."""

    def test_the_overview_opens_with_its_text(self, qtbot):
        from gratinglab.gui.qt.main_window import MainWindow
        from gratinglab.gui.qt.theory_viewer import TheoryViewer
        from gratinglab.metrology.wiki import pages

        overview = pages()[0]
        window = MainWindow()
        qtbot.addWidget(window)
        try:
            page_action(window, "metrology", menu_label(overview.title)).trigger()
            viewers = window.findChildren(TheoryViewer)
            assert len(viewers) == 1, "the menu entry opened no page"
            qtbot.addWidget(viewers[0])
            text = viewers[0]._browser.toPlainText()
            assert overview.title in text
            assert "Approximate method" not in text, "a measurement page is not a solver's"
        finally:
            window.close()

