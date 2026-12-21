"""Pooling several scans of one sample, and grouping samples by temperature.

`combine_scans` is where scans' uncertainties are combined, so these pin the
rule its comment states: separate scans are independent, their effective
sample sizes add, and the pooled ICC is only a descriptor.
"""

import numpy as np
import pytest

from gratinglab.metrology.data.aggregation import (
    combine_scans,
    extract_temperatures_for_output,
    group_by_temperature,
)


def _scan(angles, *, n_effective=None, icc=None, period_nm=1000.0,
          groove_periods=None, mean_steep=70.0, label="A", temperature=None,
          filename="scan.spm"):
    scan = {
        "filename": filename,
        "all_angles": list(angles),
        "mean_slope": float(np.tan(np.radians(np.mean(angles)))),
        "mean_steep": mean_steep,
        "quality": [1.0] * len(angles),
        "period_nm": period_nm,
        "n_effective": n_effective,
        "icc": icc,
        "label": label,
    }
    if groove_periods is not None:
        scan["groove_periods"] = list(groove_periods)
    if temperature is not None:
        scan["temperature"] = temperature
    return scan


class TestCombineScans:
    def test_one_scan_comes_back_marked_and_the_input_is_untouched(self):
        scan = _scan([29.0, 30.0])
        combined = combine_scans([scan])
        assert combined["n_scans"] == 1
        assert combined["all_angles"] == [29.0, 30.0]
        assert "n_scans" not in scan

    def test_angles_are_pooled_across_scans(self):
        a, b = [29.0, 29.5, 30.0], [30.5, 31.0]
        combined = combine_scans([_scan(a), _scan(b)])
        pooled = a + b
        assert combined["n_scans"] == 2
        assert combined["n_grooves"] == 5
        assert combined["mean_angle"] == pytest.approx(np.mean(pooled))
        assert combined["std_angle"] == pytest.approx(np.std(pooled))
        assert (combined["min_angle"], combined["max_angle"]) == (29.0, 31.0)

    def test_effective_sizes_add_because_scans_are_independent(self):
        """Each scan's n_effective already carries its own row-group
        correlation, so the pooled one is their sum, and the corrected
        standard error divides the pooled spread by its square root."""
        a, b = [29.0, 29.5, 30.0, 30.5], [30.0, 31.0, 31.5]
        combined = combine_scans([_scan(a, n_effective=2.0, icc=0.5),
                                  _scan(b, n_effective=1.5, icc=0.2)])
        std = np.std(a + b)
        assert combined["n_effective"] == pytest.approx(3.5)
        assert combined["sem_corrected"] == pytest.approx(std / np.sqrt(3.5))
        assert combined["sem"] == pytest.approx(std / np.sqrt(7))
        assert combined["sem_corrected"] > combined["sem"]

    def test_the_icc_is_weighted_by_each_scans_groove_count(self):
        combined = combine_scans([_scan([29.0] * 4, n_effective=2.0, icc=0.6),
                                  _scan([30.0] * 1, n_effective=1.0, icc=0.1)])
        assert combined["icc"] == pytest.approx((4 * 0.6 + 1 * 0.1) / 5)

    def test_a_scan_without_an_effective_size_falls_back_to_counting_grooves(self):
        """With no correction available for one scan, none is applied to the
        pool: the corrected and uncorrected errors agree."""
        combined = combine_scans([_scan([29.0, 30.0], n_effective=1.2),
                                  _scan([31.0, 32.0], n_effective=None)])
        assert combined["n_effective"] == 4.0
        assert combined["sem_corrected"] == pytest.approx(combined["sem"])

    def test_no_usable_icc_is_nan_not_zero(self):
        combined = combine_scans([_scan([29.0]), _scan([30.0], icc=float("nan"))])
        assert np.isnan(combined["icc"])

    def test_measured_groove_periods_win_over_each_scans_period(self):
        combined = combine_scans([
            _scan([29.0], period_nm=900.0, groove_periods=[998.0, 1002.0]),
            _scan([30.0], period_nm=950.0, groove_periods=[1000.0]),
        ])
        assert combined["period_nm"] == pytest.approx(1000.0)
        assert combined["period_std"] == pytest.approx(np.std([998.0, 1002.0, 1000.0]))

    def test_without_groove_periods_the_scan_periods_are_averaged(self):
        combined = combine_scans([_scan([29.0], period_nm=990.0),
                                  _scan([30.0], period_nm=1010.0)])
        assert combined["period_nm"] == pytest.approx(1000.0)
        assert combined["period_std"] == pytest.approx(10.0)

    def test_a_scan_without_a_steep_facet_is_left_out_of_its_mean(self):
        combined = combine_scans([_scan([29.0], mean_steep=None),
                                  _scan([30.0], mean_steep=72.0)])
        assert combined["mean_steep"] == 72.0
        none = combine_scans([_scan([29.0], mean_steep=None),
                              _scan([30.0], mean_steep=None)])
        assert none["mean_steep"] is None

    def test_the_first_scans_label_and_temperature_are_kept(self):
        combined = combine_scans([_scan([29.0], label="X", temperature=25.0),
                                  _scan([30.0], label="Y", temperature=25.0)])
        assert combined["label"] == "X"
        assert combined["temperature"] == 25.0
        assert len(combined["individual_scans"]) == 2


class TestGroupByTemperature:
    def test_master_first_then_temperatures_in_numeric_order(self):
        results = [_scan([29.0]), _scan([30.0]), _scan([31.0]), _scan([32.0])]
        _, _, order = group_by_temperature(
            results, ["100", "master", "5.5", "25"], [100, None, 5.5, 25])
        # Numeric, not string, order: "100C" would sort before "25C".
        assert order == ["master", "5.5C", "25C", "100C"]

    def test_scans_at_one_temperature_are_combined_under_a_generic_label(self):
        results = [_scan([29.0]), _scan([30.0]), _scan([31.0])]
        grouped, labels, order = group_by_temperature(
            results, ["run 1", "run 2", "single"], [200, 200, 300])
        assert grouped["200C"]["n_scans"] == 2
        assert grouped["200C"]["n_grooves"] == 2
        assert labels["200C"] == "200°C"
        assert labels["300C"] == "single"
        assert grouped["300C"]["n_scans"] == 1
        assert order == ["200C", "300C"]

    def test_no_master_means_none_is_listed(self):
        _, _, order = group_by_temperature([_scan([29.0])], ["a"], [20])
        assert order == ["20C"]

    def test_the_output_temperatures_invert_the_keys(self):
        grouped, _, order = group_by_temperature(
            [_scan([29.0]), _scan([30.0]), _scan([31.0])],
            ["m", "a", "b"], [None, 150, 5.5])
        assert extract_temperatures_for_output(grouped, order) == [None, 5.5, 150.0]
