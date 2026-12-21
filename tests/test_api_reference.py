"""docs/api.md is the source, read: these fail when the two drift apart.

The page is written by ``tools/api_reference.py`` from each module's
``__all__``, signatures and docstrings, so the fix for a failure here is to
rerun that script, not to edit the page.
"""

import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def reference():
    spec = importlib.util.spec_from_file_location(
        "api_reference", REPO / "tools" / "api_reference.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_page_matches_the_source(reference):
    page = (REPO / "docs" / "api.md").read_text(encoding="utf-8")
    assert page == reference.build(), (
        "docs/api.md is out of date: run python tools/api_reference.py"
    )


def test_every_top_level_name_has_an_entry(reference):
    """Each name a script can import from ``gratinglab`` resolves to a
    definition, and the page has a heading for it under a listed module."""
    page = (REPO / "docs" / "api.md").read_text(encoding="utf-8")
    for name in reference._exports("gratinglab"):
        home, node = reference.resolve("gratinglab", name)
        if name != "materials":  # a subpackage, documented as a module
            assert node is not None, f"gratinglab.{name} has no definition in the source"
        assert f"`{name}`" in page


def test_nothing_on_the_page_failed_to_resolve():
    page = (REPO / "docs" / "api.md").read_text(encoding="utf-8")
    assert "(no definition found in the source)" not in page


def test_every_listed_module_exists(reference):
    for _, modules in reference.SECTIONS:
        for module in modules:
            assert reference._module_path(module).is_file(), module


@pytest.mark.parametrize("doc, expected", [
    ("Solve.\n\nParameters\n----------\nn : int\n    How many. More text.\n"
     "m\n    Another one.\n\nReturns\n-------\nx\n    Not a parameter.\n",
     [("n", "How many."), ("m", "Another one.")]),
    ("No parameters here.", []),
])
def test_reads_numpy_style_parameters(reference, doc, expected):
    assert reference.parameters(doc) == expected
