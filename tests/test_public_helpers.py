"""Public helpers that no other test names.

Each of these is reached by a solver or a reader somewhere, so a regression
would eventually show up as a wrong efficiency. Pinning them here makes the
failure name the helper instead of a number three layers further on.
"""

import os
from pathlib import Path

import numpy as np
import pytest

from gratinglab import materials
from gratinglab.geometry import horizon_clearance, horizon_visible
from gratinglab.materials.elements import WEIGHTS
from gratinglab.materials.factors import molar_mass
from gratinglab.materials.optical import cxro_density, write_ari
from gratinglab.profiles._polyline import CORNER_TURN_DEGREES, polyline_has_bends


class TestHorizonClearance:
    PERIOD = 1000.0
    N = 400

    def _sawtooth(self, blaze_deg=29.5, antiblaze_deg=70.5):
        """Heights (nm) of a blazed groove sampled at t = i / N."""
        t = np.arange(self.N) / self.N
        s_b = np.tan(np.radians(blaze_deg))
        s_a = np.tan(np.radians(antiblaze_deg))
        apex = (1.0 / s_b) / (1.0 / s_b + 1.0 / s_a)
        rise = t * self.PERIOD * s_b
        fall = (1.0 - t) * self.PERIOD * s_a
        return np.where(t <= apex, rise, fall)

    @pytest.mark.parametrize("angle_deg", [-80.0, -39.0, 15.0, 19.99, 39.0, 80.0])
    def test_its_sign_is_the_visibility_mask(self, angle_deg):
        """The docstring's claim: clearance >= 0 is exactly horizon_visible."""
        height = self._sawtooth()
        angle = np.radians(angle_deg)
        clear = horizon_clearance(height, self.PERIOD, angle)
        np.testing.assert_array_equal(
            clear >= 0.0, horizon_visible(height, self.PERIOD, angle)
        )

    def test_straight_down_clears_everything(self):
        clear = horizon_clearance(self._sawtooth(), self.PERIOD, 0.0)
        assert np.isposinf(clear).all()
        assert clear.shape == (self.N,)

    @pytest.mark.parametrize("angle_deg", [10.0, 45.0, 85.0])
    def test_a_flat_surface_clears_by_one_cell_of_drop(self, angle_deg):
        """On a flat surface each point clears the point just upstream of it
        by the ray's drop over one sample, cot(angle) * period / N. The
        horizon is exclusive, so this is strictly positive, not zero."""
        angle = np.radians(angle_deg)
        clear = horizon_clearance(np.zeros(self.N), self.PERIOD, angle)
        expected = self.PERIOD / self.N / np.tan(angle)
        np.testing.assert_allclose(clear, expected, rtol=1e-12)

    @pytest.mark.parametrize("angle_deg", [19.99, 39.0, 80.0])
    def test_a_negative_angle_is_the_mirror_image(self, angle_deg):
        """Reversing the groove and the ray direction together changes
        nothing: the mirror branch is the same calculation run the other
        way. A sign slip in the mirror branch's linear term breaks this."""
        height = self._sawtooth()
        angle = np.radians(angle_deg)
        forward = horizon_clearance(height[::-1], self.PERIOD, angle)[::-1]
        mirrored = horizon_clearance(height, self.PERIOD, -angle)
        np.testing.assert_allclose(mirrored, forward, rtol=0, atol=1e-9)

    def test_a_cast_shadow_is_negative_and_crosses_zero_once(self):
        """Near grazing, the apex shadows the start of the next blaze facet.
        The clearance goes negative there and returns through zero once, at
        the shadow boundary, rather than flickering."""
        height = self._sawtooth()
        clear = horizon_clearance(height, self.PERIOD, np.radians(80.0))
        shadowed = clear < 0.0
        assert shadowed.any() and not shadowed.all()
        # One shadowed run per period, allowing for the wrap at t = 0.
        changes = np.count_nonzero(np.diff(np.append(shadowed, shadowed[0])))
        assert changes == 2


class TestMolarMass:
    def test_is_the_sum_of_the_tabulated_weights(self):
        assert molar_mass("SiO2") == pytest.approx(WEIGHTS["Si"] + 2 * WEIGHTS["O"])

    @pytest.mark.parametrize(
        "formula, grams_per_mole",
        [("SiO2", 60.08), ("H2O", 18.015), ("Au", 196.97), ("MgF2", 62.30)],
    )
    def test_matches_handbook_values(self, formula, grams_per_mole):
        assert molar_mass(formula) == pytest.approx(grams_per_mole, abs=0.01)


class TestCxroDensity:
    def test_reads_the_density_from_the_header(self, tmp_path):
        path = tmp_path / "Au.txt"
        path.write_text(
            " Au Density=19.32\n Energy(eV), Delta, Beta\n  200  0.0113  0.0095\n",
            encoding="utf-8",
        )
        assert cxro_density(path) == 19.32

    def test_none_when_the_header_states_none(self):
        from corpus import DATA

        assert cxro_density(DATA / "materials" / "Au.txt") is None

    def test_a_density_after_the_data_starts_is_not_header(self, tmp_path):
        """The header ends at the first numeric row, so text further down,
        however it is spelled, is not read as the file's density."""
        path = tmp_path / "Au.txt"
        path.write_text(
            " Energy(eV), Delta, Beta\n  200  0.0113  0.0095\n Density=1.0\n",
            encoding="utf-8",
        )
        assert cxro_density(path) is None

    def test_an_unparseable_density_is_none_not_an_error(self, tmp_path):
        path = tmp_path / "Au.txt"
        path.write_text(" Au Density=1.2.3\n  200  0.0113  0.0095\n", encoding="utf-8")
        assert cxro_density(path) is None


class TestLibraryDirs:
    def test_yours_come_first_and_the_bundled_one_last(self, monkeypatch, tmp_path):
        first, second = tmp_path / "a", tmp_path / "b"
        monkeypatch.setenv(
            materials.LIBRARY_ENV, os.pathsep.join([str(first), "", str(second)])
        )
        dirs = materials.library_dirs()
        assert dirs[:2] == (first, second)
        assert dirs[-1] == materials._DATA
        assert len(dirs) == 3  # the empty entry between the separators is skipped

    def test_unset_means_your_default_directory(self, monkeypatch):
        monkeypatch.delenv(materials.LIBRARY_ENV, raising=False)
        assert materials.library_dirs() == (materials.user_dir(), materials._DATA)

    def test_a_tilde_is_expanded(self, monkeypatch):
        monkeypatch.setenv(materials.LIBRARY_ENV, os.path.join("~", "tables"))
        assert materials.library_dirs()[0] == Path.home() / "tables"


class TestFromAriFile:
    def test_reads_decrement_and_absorption_not_n_and_k(self, tmp_path):
        path = tmp_path / "Pt_optical_constants_n_k.ari"
        path.write_text(
            "0.619921 0.000510 0.000106\n1.239842 0.002000 0.000400\n",
            encoding="utf-8",
        )
        table = materials.from_ari_file(path)
        assert table.name == "Pt"  # what precedes the first underscore
        np.testing.assert_array_equal(table.wavelength_nm, [0.619921, 1.239842])
        np.testing.assert_array_equal(table.decrement, [0.000510, 0.002000])
        np.testing.assert_array_equal(table.absorption, [0.000106, 0.000400])
        assert ".ari" in table.source

    def test_a_name_given_wins_over_the_file_name(self, tmp_path):
        path = tmp_path / "Pt_n_k.ari"
        path.write_text("0.62 0.0005 0.0001\n1.24 0.0020 0.0004\n", encoding="utf-8")
        assert materials.from_ari_file(path, name="platinum").name == "platinum"

    def test_round_trips_what_write_ari_writes(self, tmp_path):
        original = materials.from_ari_file(
            _write(tmp_path / "Au.ari", "0.5 0.001 0.0002\n1.0 0.004 0.0008\n")
        )
        again = materials.from_ari_file(write_ari(original, tmp_path / "copy.ari"), "Au")
        np.testing.assert_allclose(again.decrement, original.decrement)
        np.testing.assert_allclose(again.absorption, original.absorption)

    def test_two_columns_is_refused(self, tmp_path):
        path = _write(tmp_path / "bad.ari", "0.5 0.001\n1.0 0.004\n")
        with pytest.raises(ValueError, match="three columns"):
            materials.from_ari_file(path)


def _write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


class TestPolylineHasBends:
    def test_a_sharp_sawtooth_has_none(self):
        """Two facets meeting at corners far above the threshold."""
        assert not polyline_has_bends([0.0, 0.7], [0.0, 0.4])

    def test_a_collinear_midpoint_is_not_a_bend(self):
        assert not polyline_has_bends([0.0, 0.35, 0.7], [0.0, 0.2, 0.4])

    def test_a_slight_turn_is_one(self):
        """A facet broken by a turn of half the corner threshold."""
        turn = np.radians(CORNER_TURN_DEGREES / 2.0)
        first = np.radians(30.0)
        x1, y1 = 0.3 * np.cos(first), 0.3 * np.sin(first)
        x2 = x1 + 0.3 * np.cos(first + turn)
        y2 = y1 + 0.3 * np.sin(first + turn)
        assert polyline_has_bends([0.0, x1, x2], [0.0, y1, y2])

    def test_a_turn_just_over_the_threshold_is_a_corner_not_a_bend(self):
        turn = np.radians(CORNER_TURN_DEGREES * 1.5)
        first = np.radians(30.0)
        x1, y1 = 0.3 * np.cos(first), 0.3 * np.sin(first)
        x2 = x1 + 0.3 * np.cos(first + turn)
        y2 = y1 + 0.3 * np.sin(first + turn)
        assert not polyline_has_bends([0.0, x1, x2], [0.0, y1, y2])
