"""Small helpers behind masked scans and the tip correction's report.

`groove_spacings_px` is the one that matters: a spacing taken across a masked
gap is several periods, and read as one it widens the grooves' analysis
windows into the gap and inflates the measured period.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from gratinglab.metrology.core.region_mask import (
    groove_spacings_px,
    has_mask,
    nan_mean_rows,
)
from gratinglab.metrology.core.tip import format_angles


class TestGrooveSpacings:
    def test_without_nan_it_is_the_plain_difference(self):
        centers = [10, 60, 111, 160]
        profile = np.zeros(200)
        np.testing.assert_array_equal(groove_spacings_px(centers, profile), [50, 51, 49])

    def test_a_gap_between_two_grooves_makes_their_spacing_nan(self):
        profile = np.zeros(200)
        profile[80:95] = np.nan  # masked between the second and third groove
        spacings = groove_spacings_px([10, 60, 111, 160], profile)
        assert spacings[0] == 50 and spacings[2] == 49
        assert np.isnan(spacings[1])

    def test_nan_on_a_groove_centre_counts_as_between(self):
        """The window is inclusive at both ends, so NaN exactly at a centre
        breaks the spacings on both sides of it."""
        profile = np.zeros(200)
        profile[60] = np.nan
        spacings = groove_spacings_px([10, 60, 111], profile)
        assert np.isnan(spacings).all()

    def test_nan_outside_every_pair_changes_nothing(self):
        profile = np.zeros(200)
        profile[:5] = np.nan
        profile[190:] = np.nan
        np.testing.assert_array_equal(groove_spacings_px([10, 60, 111], profile), [50, 51])


class TestNanMeanRows:
    def test_matches_np_mean_exactly_when_nothing_is_missing(self):
        rng = np.random.default_rng(0)
        data = rng.normal(size=(7, 13))
        np.testing.assert_array_equal(nan_mean_rows(data), np.mean(data, axis=0))

    def test_skips_missing_lines_column_by_column(self):
        data = np.array([[1.0, 2.0, np.nan],
                         [3.0, np.nan, np.nan],
                         [5.0, 6.0, np.nan]])
        means = nan_mean_rows(data)
        assert means[0] == 3.0
        assert means[1] == 4.0
        assert np.isnan(means[2])  # NaN on every line stays NaN, silently


class TestHasMask:
    @pytest.mark.parametrize("settings, expected", [
        (SimpleNamespace(), False),
        (SimpleNamespace(mask_rect=None, mask_rows=(), mask_cols=()), False),
        (SimpleNamespace(mask_rect=(0, 5, 0, 5)), True),
        (SimpleNamespace(mask_rows=[(3, 4)]), True),
        (SimpleNamespace(mask_cols=[(0, 2)]), True),
    ])
    def test_any_one_kind_of_mask_counts(self, settings, expected):
        assert has_mask(settings) is expected


class TestFormatAngles:
    def test_one_figure_when_the_flanks_agree(self):
        assert format_angles(20.0) == "half angle = 20 deg"
        assert format_angles(20.0, 20.0) == "half angle = 20 deg"

    def test_both_flanks_named_when_they_differ(self):
        assert format_angles(15.0, 25.5) == "half angles = 15 deg (-x) / 25.5 deg (+x)"
