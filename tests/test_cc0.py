"""The bundled CC0 tables, ``coating="cc0:<Name>"``.

Every table is loaded and its metadata checked against the file it describes;
normal-incidence reflectance is held to values published independently of
the dataset each table comes from; and the plain-name library is shown to be
untouched by any of it. The match to the refractiveindex.info source itself
needs the database, so ``tools/cc0_tables.py`` checks that when it writes a
table and records the result in the ``.json``, which is what is read here.
"""

import json

import numpy as np
import pytest

from gratinglab import ConformalLayer, materials
from gratinglab.materials import cc0
from gratinglab.mirror import Mirror

NAMES = ("Ag", "Al", "Au", "MgF2", "Pt", "SiO2", "fused-silica")
TABLES = cc0.available()


def reflectance(name, wavelength_nm):
    n, k = cc0.nk(name, wavelength_nm)
    index = n + 1j * k
    return np.abs((index - 1) / (index + 1)) ** 2


def test_the_seven_tables_are_bundled():
    assert TABLES == tuple(f"cc0:{n}" for n in sorted(NAMES))


@pytest.mark.parametrize("name", TABLES)
class TestEveryTable:
    def test_it_loads_through_lookup_as_its_own_name(self, name):
        table = materials.lookup(name)
        assert table.name == name
        assert table is cc0.load(name) is cc0.load(name.removeprefix("cc0:"))

    def test_the_metadata_describes_the_table(self, name):
        meta = cc0.metadata(name)
        table = cc0.load(name)
        assert meta["name"] == name
        assert meta["points"] == len(table.wavelength_nm)
        low, high = meta["wavelength_um"]
        assert table.range_nm == pytest.approx((low * 1000, high * 1000))
        # Roughly 0.2 to 25 um, cut where the dataset stops, never extended.
        source_low, source_high = meta["source"]["wavelength_um"]
        assert low == pytest.approx(max(0.2, source_low))
        assert high == pytest.approx(min(25.0, source_high))

    def test_the_metadata_carries_licence_and_citations(self, name):
        meta = cc0.metadata(name)
        assert meta["license"] == "CC0-1.0"
        assert "Sci. Data 11, 94 (2024)" in meta["database_citation"]
        assert "10.1038/s41597-023-02898-2" in meta["database_citation"]
        assert meta["reference"] and meta["doi"] and meta["short_reference"]
        assert meta["source"]["dataset"].startswith("database/data/main/")
        assert meta["source"]["commit"]

    def test_the_resampling_kept_reflectance_within_a_tenth_of_a_point(self, name):
        resampling = cc0.metadata(name)["resampling"]
        assert resampling["tolerance"] == 0.001
        assert 0 < resampling["max_reflectance_error"] <= 0.001
        assert 0 < resampling["max_index_error"] <= resampling["index_tolerance"]

    def test_the_index_is_physical(self, name):
        table = cc0.load(name)
        n, k = cc0.nk(name, table.wavelength_nm)
        assert (n > 0).all() and (k >= 0).all()
        assert np.isfinite(n).all() and np.isfinite(k).all()

    def test_the_provenance_names_the_dataset_and_the_licence(self, name):
        source = cc0.load(name).source
        assert source.startswith(f"bundled {name}: refractiveindex.info main/")
        assert "CC0" in source

    def test_nothing_is_extrapolated(self, name):
        low, high = cc0.load(name).range_nm
        with pytest.raises(ValueError, match="Extrapolating"):
            cc0.nk(name, high * 1.01)
        with pytest.raises(ValueError, match="Extrapolating"):
            cc0.nk(name, low * 0.99)


#: (table, wavelength nm, published R in percent, tolerance in points, where
#: the value comes from). Independent of the table's own paper, so a table
#: that loaded wrongly, read the wrong columns or slipped a unit cannot pass.
KNOWN = [
    # Evaporated Al: 91.6% at 550 nm and the 86-87% interband dip near
    # 826 nm (Bennett and Bennett, Physics of Thin Films 4 (1967); Palik).
    ("Al", 550.0, 91.6, 1.0, "Al, visible"),
    ("Al", 826.0, 86.6, 1.5, "Al, interband dip"),
    ("Al", 10000.0, 98.8, 0.5, "Al, infrared"),
    # Gold: about 95% at the HeNe line, about 38% below its interband edge,
    # about 99% in the thermal infrared.
    ("Au", 633.0, 95.0, 1.0, "Au, HeNe"),
    ("Au", 400.0, 38.5, 2.5, "Au, below the edge"),
    ("Au", 10000.0, 99.0, 0.5, "Au, infrared"),
    # Silver: about 98.5% across the red, and the plasma minimum of a few
    # percent at 320 nm.
    ("Ag", 633.0, 98.6, 1.0, "Ag, HeNe"),
    ("Ag", 320.0, 4.5, 3.0, "Ag, plasma minimum"),
    # Fused silica, Malitson's Sellmeier n = 1.45702 at 633 nm, so
    # R = ((n - 1) / (n + 1))^2 = 3.46%: a dielectric pins n tightly.
    ("fused-silica", 632.8, 3.46, 0.05, "fused silica, Malitson"),
    # MgF2 film, n about 1.38 at 633 nm: 2.5%.
    ("MgF2", 633.0, 2.55, 0.15, "MgF2 film"),
    # Pt: the sources disagree by 10-20 points (docs/cc0-materials.md), so
    # this only says the table is Pt-like: 70-85% at 1 um.
    ("Pt", 1000.0, 78.0, 7.0, "Pt, near infrared"),
]


@pytest.mark.parametrize(
    "name, wavelength_nm, percent, points, label", KNOWN, ids=[k[-1] for k in KNOWN]
)
def test_normal_incidence_reflectance_matches_published_values(
    name, wavelength_nm, percent, points, label
):
    assert 100 * reflectance(name, wavelength_nm) == pytest.approx(percent, abs=points)


def test_the_loader_matches_the_fresnel_layer():
    """`nk` and `OpticalConstants.n` are one interpolation, and the mirror
    reads it: a thick Al film on fused silica is bulk Al at normal incidence."""
    wavelength = np.array([300.0, 550.0, 2000.0])
    mirror = Mirror("cc0:fused-silica", layers=(ConformalLayer(material="cc0:Al", thickness=200.0),))
    assert mirror.reflectivity(90.0, wavelength) == pytest.approx(
        reflectance("Al", wavelength), abs=1e-6
    )


def test_the_csv_is_the_plain_nk_format():
    """A user can copy one into their library and read it as their own."""
    path = cc0.data_dir() / "Au.csv"
    mine = materials.from_nk_file(path)
    assert np.array_equal(mine.wavelength_nm, cc0.load("Au").wavelength_nm)
    assert json.loads((cc0.data_dir() / "Au.json").read_text(encoding="utf-8"))["table"] == "Au.csv"


class TestPlainNamesAreUnchanged:
    def test_available_lists_no_cc0_table(self):
        assert not [n for n in materials.available() if n.startswith("cc0:")]

    def test_an_empty_library_still_refuses_a_plain_name(self, monkeypatch, tmp_path):
        monkeypatch.setattr(materials, "_DATA", tmp_path)
        assert materials.available() == ()
        with pytest.raises(materials.UnknownMaterial, match="from_cxro_file"):
            materials.lookup("Au")

    def test_a_plain_name_is_still_the_library_s_table(self):
        assert "cc0" not in materials.lookup("Au").source

    def test_an_unknown_cc0_name_is_refused_naming_the_seven(self):
        with pytest.raises(materials.UnknownMaterial, match="cc0:Au, cc0:MgF2"):
            materials.lookup("cc0:Cu")

    def test_a_density_cannot_follow_one(self):
        with pytest.raises(materials.UnknownMaterial, match="density"):
            materials.lookup("cc0:Au@17.5")
