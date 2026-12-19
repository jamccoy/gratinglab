"""Shared fixtures.

The real PCGrate corpus is reference data belonging to the research group and is
deliberately **not** committed. Tests that need it skip cleanly when it is
absent, so the suite runs anywhere. Point ``GRATINGLAB_REF_DIR`` elsewhere to
override the default location.

The Qt and matplotlib environment used to be settled here. It now comes from
``endstation``'s pytest plugin, which is loaded through an entry point and so
runs *before* any conftest is imported -- which is the timing this actually
needs, since both the Qt platform plugin and the matplotlib backend bind at
first import and a root conftest is imported before ``pytest_configure``.

It still uses ``setdefault`` throughout, so ``QT_QPA_PLATFORM=cocoa pytest ...``
still lets you watch a test drive a real window.
"""

import os
import tempfile
from pathlib import Path

import pytest
from endstation.testing.plugin import data_dir_fixture

# Re-exported so existing fixtures keep working. The definitions live in
# `corpus.py` because a module-level `from .conftest import ...` breaks under
# a tool that drives pytest in-process from a copied tree -- see that file.
from corpus import DATA, DEFAULT_REF_DIR, reference_dir  # noqa: F401

# Your own material library (``~/.gratinglab/materials``, or wherever
# GRATINGLAB_MATERIALS points) must not leak into the suite: a test that passes
# because of a table on one machine fails on the next. An empty directory, set
# at import rather than in a fixture, because `parametrize(materials.available())`
# runs at collection, before any fixture would. A test that wants a library
# sets the variable itself with monkeypatch, which restores this afterwards.
os.environ["GRATINGLAB_MATERIALS"] = tempfile.mkdtemp(prefix="gratinglab-no-library-")

# No test may print the new-release notice or ask PyPI from a background
# thread (gratinglab/updates.py). tests/test_updates.py passes its own
# environment, clock and file instead.
os.environ["GRATINGLAB_NO_UPDATE_CHECK"] = "1"

# The repository carries no real optical constants, so the bundled library the
# suite searches is `data/materials/`, whose `Au.txt` is an invented gold-sized
# X-ray table (see `make_au.py` there). `coating="Au"` means that table in every
# test. Set at import for the same collection-time reason as above.
from gratinglab import materials  # noqa: E402

materials._DATA = DATA / "materials"

# The same for the GUI's settings (gui/qt/theming.py): an INI file of the
# suite's own, pinned to the light theme, so no test reads or writes the
# user's settings and none depends on whether this machine is in dark mode.
_settings = Path(tempfile.mkdtemp(prefix="gratinglab-settings-")) / "settings.ini"
_settings.write_text("[appearance]\ntheme=light\n", encoding="utf-8")
os.environ["GRATINGLAB_SETTINGS"] = str(_settings)


@pytest.fixture(autouse=True)
def _no_remembered_layout_or_folders():
    """Start every test with no saved window layout, last folder or panel state.

    The windows save both on close (gui/qt/recent.py), and the INI above is
    shared by the whole session, so without this one test's closed window
    would set the size and starting folder of the next.
    """
    try:
        from PySide6.QtCore import QSettings
    except ImportError:
        yield
        return
    store = QSettings(str(_settings), QSettings.Format.IniFormat)
    store.remove("windows")
    store.remove("folders")
    store.remove("panels")
    store.sync()
    yield


#: The PCGrate corpus, or a skip that names GRATINGLAB_REF_DIR. Session-scoped.
ref_dir = data_dir_fixture("GRATINGLAB_REF_DIR", DEFAULT_REF_DIR)


@pytest.fixture(scope="session")
def synthetic_wavescan() -> Path:
    return DATA / "synthetic_wavescan.txt"
