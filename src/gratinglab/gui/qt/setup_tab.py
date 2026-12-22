"""The Setup tab: what optical constants are installed, and where from.

Until the materials layer existed, this tab was a stub that stated as much
instead of offering a coating field that did nothing, because an error or a
no-op must never be presented as a real choice (`docs/theory/scalar.md` §5,
on why the obliquity factor was removed instead of being kept as an "opt-in
variant").

The layer now exists, but the control it was waiting for was not placed
here. `coating` and `roughness` are :class:`~gratinglab.problem.Problem`
fields, so they belong in the geometry dock beside the period: one `Problem`
feeds every solver tab, and a second place to set it would be a second source
of truth for the same value.

This tab is the reference page: which tables are installed and what they were
derived from, what a coating means to each solver, and how a library is laid
out. It is reading matter, not an input, and it has no controls. The actions
on the library (adding a table, rescanning, opening the folder) are on the
coatings window's Materials tab, in :mod:`.library_bar`, beside the list they
change; the window calls :meth:`SetupTab.refresh` when they do.
"""

from __future__ import annotations

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QVBoxLayout, QWidget

from ..docs import TheoryPage
from .theory_viewer import ReadingBrowser, render_into

#: What each reader's ``source`` string starts with, and what to cite for it.
_CITATIONS = {
    "CXRO/Henke": (
        "**CXRO/Henke tables** are the Henke–Gullikson–Davis compilation. Work "
        "using them should cite *X-ray interactions: photoabsorption, "
        "scattering, transmission, and reflection at E = 50–30000 eV, "
        "Z = 1–92*, Atomic Data and Nuclear Data Tables **54** (2), 181–342 "
        "(1993)."
    ),
    "refractiveindex.info": (
        "**refractiveindex.info tables** each come from a measurement of their "
        "own, named in the Source column above and carried into every "
        "result's provenance. Cite that measurement, not the database."
    ),
    "PCGrate": (
        "**PCGrate `.ari` tables** carry no citation of their own: the "
        "provenance names the file and nothing more, so record where it came "
        "from beside it."
    ),
}

__all__ = ["SetupTab", "library_page"]


def library_page() -> str:
    """The tab's markdown, built from the installed tables.

    It is generated instead of written out by hand, so it cannot drift from
    what `materials.available()` returns, whereas a hand-maintained list is
    correct only on the day it is written.
    """
    from ...materials import LIBRARY_ENV, available, library_dirs, lookup

    try:
        names = available()
        unlisted = ""
    except ValueError as refused:  # two tables for one name in one directory
        names, unlisted = (), f"**A library could not be read:** {refused}\n\n"
    kinds: set[str] = set()
    if not names:
        listing = unlisted + (
            "**No tables are installed.** The package ships none. Download "
            "a CXRO/Henke export and add it to a library below to use it as "
            "a coating.\n"
        )
    else:
        rows = ["| Material | Range | Points | Source |", "|---|---|---|---|"]
        for name in names:
            # One row per table, and an unreadable file is a row saying so
            # rather than a page that fails: a library is the user's own
            # directory and can hold anything, including a .yml file on an
            # install without the refractiveindex extra (MissingExtra).
            try:
                table = lookup(name)
            except (OSError, ValueError, ImportError) as unreadable:
                rows.append(f"| `{name}` | unreadable | | {unreadable} |")
                continue
            kinds.update(k for k in _CITATIONS if table.source.startswith(k))
            low, high = table.range_nm
            rows.append(
                f"| `{name}` | {low:.3g} – {high:.3g} nm | "
                f"{len(table.wavelength_nm)} | {table.source} |"
            )
        listing = unlisted + "\n".join(rows) + "\n"

    searched = "\n".join(f"    {d}" for d in library_dirs())
    # Cite what is installed; with nothing installed, every kind a library
    # could hold, since that is what the next table will be.
    citations = "\n\n".join(
        text for kind, text in _CITATIONS.items() if kind in kinds or not kinds
    )

    return f"""\
# Materials

Optical constants for the **Grating** material and the layers in the geometry
panel's Surface group. The coatings window (**Design a coating** on the main
menu) previews any of them on its **Materials** tab and adds new ones. On the Scalar tab, naming a grating material applies its Fresnel reflectivity and makes the result
*absolute*; leaving it empty gives efficiency *relative* to a perfect
reflector. The provenance panel on each solver tab shows which applies.

{listing}
Asking for a wavelength outside a table's range **raises** an error;
optical constants are never extrapolated.

## What the coating means to the integral solver

The **Conductivity** selector on the Integral tab decides whether the coating
is read at all, because there the material is the boundary condition rather
than a factor applied afterwards.

- **perfect** (default) is a perfectly conducting boundary. It has no material
  in it, so a named coating is *ignored*, and the provenance panel says so.
  Efficiencies are relative to a perfect reflector and sum to 1, so the
  deviation of the sum measures the discretisation error.
- **tabulated** reads the coating's complex index at every wavelength and
  solves the coupled system of Goray & Schmidt (2010). Efficiencies are
  absolute, the absorbed fraction is computed independently, and `R + A = 1`
  replaces the sum rule. It needs a coating, and the form reports an error
  without one.

Folding a Fresnel reflectivity onto a perfect-conductivity result is **not**
equivalent to either of these, so the integral tab offers no reflectivity
model.

Tabulated costs roughly twice as much per wavelength, and demands a finer
mesh: the field oscillates and decays inside the material on the scale
`λ/|n|`, and the **Boundary pts** guard refuses a mesh that cannot resolve it,
naming the number it needs.

## Adding a material

On the coatings window's **Materials** tab, **Add material…** picks a table, asks the name it
should have as a coating, reads it to prove it is usable, and copies it into
your library; the dock's material dropdowns have it at once. **Rescan
library** re-reads the directories after you add or remove a file yourself,
and **Open library folder** opens the first of them, creating it if it does
not exist yet.

A library is a directory of tables, one material per file and named for it.
Any of these, saved as `Pt` plus its suffix, is the coating `Pt`:

- `Pt.txt`: an `(Energy, Delta, Beta)` export from
  [CXRO](https://henke.lbl.gov/optical_constants/), for X-rays.
- `Pt.yml`: a file from [refractiveindex.info](https://refractiveindex.info),
  ultraviolet to infrared. The database names files for their authors
  (`Au/nk/Johnson.yml`), so rename it to the material. Needs the
  `refractiveindex` extra.
- `Pt.ari`: a PCGrate table.
- `Pt.nk` or `Pt.csv`: your own columns of wavelength, n and k, whose header
  names the wavelength unit (`wavelength (nm), n, k`).

One element's atomic scattering factors, saved as `Si.nff` from CXRO's
per-element tables, are not a coating by themselves: with a formula and a
density they give one, as `factors:SiO2@2.2`. The coatings window's Materials
tab builds that name.

These directories are searched in this order, so a table of your own replaces
a bundled one of the same name:

{searched}

The first is yours. Set `{LIBRARY_ENV}` to use other directories instead,
separated as your platform separates `PATH`. The list above reads them, so no
code changes. Or load a table from anywhere without adding it:

    from gratinglab import materials
    nickel = materials.from_cxro_file("Ni_CXRO.txt")

## Provenance

{citations}

The package ships no tables: it carries only data that is its own or in the
public domain, and no published table is clearly either. `SOURCES.md` beside
the bundled directory records why. Each table's source names the file it was read from,
so a result's provenance says which library answered.

## Surface roughness

The **Roughness σ** field damps the reflectivity through the Névot–Croce
factor. It has no effect without a coating. Debye–Waller is offered
alongside it in the **Roughness** selector on the Scalar tab; the two differ by
about 1% near the critical angle, reverse order well below it, and converge far
above it.

## Free-standing bars

**Support** in the Surface group says what is below the grooves. On
**Substrate** (default) they are cut into the Grating material, which carries
on below them. On **Free-standing** the Grating material, now labeled
**Bars**, stands in vacuum, as an X-ray transmission grating's bars do, and
**Membrane** can put a flat film under them: a material and a thickness in
nm, written as a layer is. The transmitted orders then leave into vacuum.

The RCWA and Scalar tabs solve it; the Integral and C-method tabs refuse it.
Scalar's zero order is its least reliable result, up to 17% high against
RCWA on bars with vertical walls, and its provenance panel says so on every
free-standing solve. `docs/theory/scalar-transmission.md` section 9 has the measurements.

## Reflectivity across the groove

The **Reflectivity** selector on the Scalar tab chooses how much of the groove
the reflection calculation looks at, and also has no effect without a coating.

- **local** (default) evaluates the Fresnel amplitude at every quadrature point
  from the local facet tilt and carries it inside the diffraction integral. A
  groove whose reflectivity varies across the cycle is an amplitude grating as
  well as a phase grating, so reflectivity becomes order-dependent.
- **average** takes the groove-cycle mean of the intensity: one factor per
  wavelength, but one that sees the shadowing.
- **facet**: a single reflectivity at the active-facet angle, kept for
  reproducing earlier runs. It breaks reciprocity.

A facet turned away from the beam contributes nothing under the two resolved
models. On a blazed groove that can be a sixth of the period, and it can drive
a weak order to exactly zero; the provenance panel flags such an order so it
is not mistaken for one passing off.
"""


class SetupTab(QWidget):
    """Reference material, presented as a page.

    It has no ``solve_requested`` or ``build_options``, because it is not
    part of the solve/cancel contract that every solver tab implements, and
    ``MainWindow`` never routes a solve to it. It has no controls either;
    :meth:`refresh` redraws the page when the library changes.
    """

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._browser = ReadingBrowser()
        self._browser.setOpenExternalLinks(False)
        self._browser.setOpenLinks(False)
        # Links leave for the system browser; the page itself never navigates.
        self._browser.anchorClicked.connect(self._follow)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.addWidget(self._browser)
        self._render()
        from . import theming

        theming.subscribe(self._on_theme)

    def _on_theme(self, _theme) -> None:
        # A bound method, not a lambda: Qt drops the connection when this
        # widget is destroyed, and would keep calling a lambda into a corpse.
        self._render()

    def refresh(self) -> None:
        """Rebuild the page from the library as it is now."""
        self._render()

    # -- page -------------------------------------------------------------

    def _follow(self, url: QUrl) -> None:
        if url.scheme() in ("http", "https"):
            QDesktopServices.openUrl(url)

    def _render(self) -> None:
        page = TheoryPage(
            name="setup",
            title="Setup",
            available=True,
            path=None,
            text=library_page(),
            # Not an approximate method -- suppresses the "approximate" banner,
            # which would be nonsense on a page about where data came from.
            rigorous=True,
        )
        render_into(
            self._browser,
            page,
            device_pixel_ratio=self.devicePixelRatioF(),
            text_color=self.palette().windowText().color().name(),
        )
