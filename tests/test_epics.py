"""The bundled X-ray scattering factors, ``coating="epics:<formula>[@<density>]"``.

The reference values come from **outside these files**: Chantler's FFAST
tables (NIST SRD 66), read through ``xraydb`` on 2026-12-19, for the
decrement and absorption of common coatings at 8047.8 eV (Cu K-alpha) and
1 keV, and every element's f1 at 30 keV. The files are adapted from LLNL's EPICS2025, whose
photoabsorption runs a few percent above FFAST's, so beta is held to 10% and
delta, which the Kramers-Kronig transform sets, to 1% at 8 keV and 3% at 1 keV.
"""

import pytest

from gratinglab import materials
from gratinglab.materials import epics
from gratinglab.materials.optical import HC_EV_NM

ELEMENTS = ("Ag", "Al", "Au", "B", "C", "Co", "Cr", "Cu", "F", "Fe", "H", "Ir", "Mg",
            "Mo", "N", "Ni", "O", "Pd", "Pt", "Rh", "Ru", "Si", "Ta", "Ti", "W")

#: (name, photon energy eV, Chantler delta, Chantler beta)
CHANTLER = [
    ("epics:Au", 8047.8, 4.6762e-05, 4.5284e-06),
    ("epics:Pt", 8047.8, 5.1631e-05, 4.8136e-06),
    ("epics:Ni", 8047.8, 2.4282e-05, 4.9133e-07),
    ("epics:Si", 8047.8, 7.5734e-06, 1.7535e-07),
    ("epics:SiO2", 8047.8, 7.1209e-06, 9.2431e-08),
    ("epics:C", 8047.8, 7.0638e-06, 1.0601e-08),
    ("epics:Au", 1000.0, 2.1274e-03, 8.4672e-04),
    ("epics:Pt", 1000.0, 2.3380e-03, 8.9539e-04),
    ("epics:Si", 1000.0, 4.4253e-04, 3.3699e-05),
    ("epics:SiO2", 1000.0, 4.4586e-04, 6.5952e-05),
]


def test_the_bundled_elements():
    assert epics.available() == tuple(sorted(ELEMENTS))
    files = {p.name for p in epics.data_dir().iterdir()}
    assert files == {f"{s}.nff" for s in ELEMENTS} | {"metadata.json", "LICENSE.md"}


def test_the_licence_travels_with_the_files():
    """CC BY 4.0 asks for credit, a link to the licence and the changes."""
    text = (epics.data_dir() / "LICENSE.md").read_text(encoding="utf-8")
    for needed in ("Lawrence Livermore National Laboratory", "EPICS2025",
                   "https://creativecommons.org/licenses/by/4.0/", "Changes made"):
        assert needed in text
    meta = epics.metadata()
    assert meta["license"] == "CC-BY-4.0" and "Lawrence Livermore" in meta["attribution"]
    assert "CC BY 4.0" in materials.lookup("epics:Au").source


@pytest.mark.parametrize("symbol", ELEMENTS)
def test_each_element_covers_100_ev_to_30_kev(symbol):
    table = epics.scattering_factors(symbol)
    assert table.energy_ev[0] == pytest.approx(100.0) and table.energy_ev[-1] == pytest.approx(30000.0)
    assert (table.f2 >= 0).all()
    assert len(table.energy_ev) == epics.metadata()["elements"][symbol]["rows"]


#: Chantler's f1 (Z plus f') at 30 keV, read through xraydb on 2026-12-19.
F1_30KEV = {
    "Ag": 46.14, "Al": 13.016, "Au": 78.374, "B": 4.998, "C": 5.998, "Co": 27.205,
    "Cr": 24.154, "Cu": 29.237, "F": 9.001, "Fe": 26.187, "H": 0.999, "Ir": 76.42,
    "Mg": 12.01, "Mo": 41.968, "N": 6.999, "Ni": 28.22, "O": 7.999, "Pd": 45.401,
    "Pt": 77.413, "Rh": 44.597, "Ru": 43.758, "Si": 14.022, "Ta": 72.404, "Ti": 22.12,
    "W": 73.416,
}


@pytest.mark.parametrize("symbol", ELEMENTS)
def test_f1_at_30_kev_agrees_with_chantler(symbol):
    """Far above most edges f1 is nearly Z less the relativistic correction,
    so this checks the Kramers-Kronig transform and the Z* term together."""
    assert epics.scattering_factors(symbol).f1[-1] == pytest.approx(F1_30KEV[symbol], rel=2e-3, abs=0.01)


@pytest.mark.parametrize("name, energy, delta, beta", CHANTLER)
def test_the_index_agrees_with_chantler(name, energy, delta, beta):
    d, b = materials.lookup(name).at([HC_EV_NM / energy])
    assert d[0] == pytest.approx(delta, rel=0.01 if energy > 5000 else 0.03)
    assert b[0] == pytest.approx(beta, rel=0.10)


def test_a_density_of_your_own():
    """Decrement and absorption scale with density."""
    bulk = materials.lookup("epics:Au").at([1.0])
    film = materials.lookup("epics:Au@18.0").at([1.0])
    assert film[0][0] / bulk[0][0] == pytest.approx(18.0 / 19.32)
    assert materials.lookup("epics:Au@18.0").name == "epics:Au@18"


def test_no_values_below_100_ev():
    """The library's authors advise against its photoionization data there."""
    with pytest.raises(ValueError):
        materials.lookup("epics:Au").at([HC_EV_NM / 80.0])


def test_an_element_that_is_not_bundled_is_refused():
    with pytest.raises(materials.UnknownMaterial) as caught:
        materials.lookup("epics:ZrO2@5.7")
    assert "Zr" in str(caught.value)


def test_a_formula_with_no_default_density_needs_one():
    with pytest.raises(ValueError, match="epics:B4C@"):
        materials.lookup("epics:B4C")
    assert materials.lookup("epics:B4C@2.52").name == "epics:B4C@2.52"


def test_plain_names_are_untouched():
    """Nothing here is in a library, so a plain "Au" still means yours."""
    assert not any(n.startswith("epics:") for n in materials.available())
