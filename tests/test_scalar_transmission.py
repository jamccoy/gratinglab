"""ScalarSolver's transmitted orders, slice 1 of the #83 design.

What holds the numbers, none of it the solver's own code:

- the flat-interface limit, against Fresnel's amplitude coefficients written
  out here (r and t, not the power formula the solver uses);
- the lamellar closed form |G_+-1|^2 = (4/pi^2) sin^2(phi/2);
- the conical reduction, by the shallow limit at the true angle of incidence;
- RCWA, on the gratings of docs/theory/scalar-transmission.md section 5.

The material tables are written into a temporary GRATINGLAB_MATERIALS, so a
user library is neither read nor changed.
"""

from __future__ import annotations

import numpy as np
import pytest

from gratinglab import Blazed, Illumination, Lamellar, Problem, Sinusoidal, get_solver
from gratinglab.solvers._scalar_transmission import (
    KLEIN_COOK_WARN,
    interface_factor,
)

scalar = get_solver("scalar")
N = 1.5


@pytest.fixture(autouse=True)
def tables(tmp_path, monkeypatch):
    """A lossless n = 1.5 glass, and one that absorbs except near 500 nm."""
    (tmp_path / "Glass15.nk").write_text(
        "wavelength (nm), n, k\n100, 1.5, 0.0\n3000, 1.5, 0.0\n", encoding="utf-8"
    )
    (tmp_path / "Patchy.nk").write_text(
        "wavelength (nm), n, k\n300, 1.5, 0.1\n400, 1.5, 0.0\n"
        "600, 1.5, 0.0\n800, 1.5, 0.1\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("GRATINGLAB_MATERIALS", str(tmp_path))


def fresnel_t(theta_deg: float, n: float, pol: str) -> float:
    """Power transmittance 1 - |r|^2 from the amplitude coefficient."""
    ci = np.cos(np.radians(theta_deg))
    ct = np.sqrt(1.0 - (np.sin(np.radians(theta_deg)) / n) ** 2)
    rs = (ci - n * ct) / (ci + n * ct)
    rp = (n * ci - ct) / (n * ci + ct)
    return {
        "TE": 1 - abs(rs) ** 2,
        "TM": 1 - abs(rp) ** 2,
        "unpolarized": 1 - 0.5 * (abs(rs) ** 2 + abs(rp) ** 2),
    }[pol]


def shallow(period: float = 5000.0, depth: float = 0.05, coating="Glass15"):
    return Problem(
        period=period,
        coating=coating,
        profile=Sinusoidal(depth_fraction=depth / period),
    )


class TestWhenThereIsATransmission:
    def test_none_without_a_coating(self):
        scan = scalar.solve(shallow(coating=None), Illumination(alpha_deg=0.0, gamma_deg=90.0), [500.0])
        assert scan.transmission is None

    def test_none_into_a_metal(self):
        scan = scalar.solve(shallow(coating="cc0:Au"), Illumination(alpha_deg=0.0, gamma_deg=90.0), [500.0])
        assert scan.transmission is None

    def test_only_the_lossless_rows_carry_orders(self):
        scan = scalar.solve(
            shallow(coating="Patchy"), Illumination(alpha_deg=0.0, gamma_deg=90.0), [350.0, 500.0, 700.0]
        )
        tr = scan.transmission
        assert tr.propagating[1].any()
        assert not tr.propagating[0].any() and not tr.propagating[2].any()
        assert (tr.efficiency[[0, 2]] == 0.0).all()
        assert any("absorbs at 2 of 3" in w for w in scan.provenance.warnings)

    def test_the_substrate_admits_more_orders_than_vacuum(self):
        """n sin b = m lambda / p: orders up to n p / lambda in the glass."""
        scan = scalar.solve(shallow(period=2000.0), Illumination(alpha_deg=0.0, gamma_deg=90.0), [500.0])
        reflected = scan.orders[scan.propagating[0]]
        transmitted = scan.transmission.orders[scan.transmission.propagating[0]]
        assert reflected.max() == 4
        assert transmitted.max() == 6


class TestFlatInterfaceLimit:
    @pytest.mark.parametrize("pol", ["TE", "TM", "unpolarized"])
    @pytest.mark.parametrize("alpha", [0.0, 30.0, -55.0])
    def test_zero_order_is_the_fresnel_transmittance(self, pol, alpha):
        scan = scalar.solve(
            shallow(), Illumination(alpha_deg=alpha, gamma_deg=90.0, polarization=pol), [500.0]
        )
        assert scan.transmission.order(0)[0] == pytest.approx(
            fresnel_t(alpha, N, pol), abs=1e-6
        )

    @pytest.mark.parametrize("alpha", [0.0, 40.0])
    def test_reflected_and_transmitted_add_to_one(self, alpha):
        """Unpolarized, because the reflected side always averages s and p."""
        scan = scalar.solve(
            shallow(), Illumination(alpha_deg=alpha, gamma_deg=90.0, polarization="unpolarized"), [500.0]
        )
        assert scan.total[0] + scan.transmission.total[0] == pytest.approx(1.0, abs=1e-6)
        assert not any("summed efficiency" in w for w in scan.provenance.warnings)

    def test_the_factor_is_unchanged_when_the_media_swap(self):
        """Vacuum into n at (A, B) against n into vacuum: the reciprocal pair."""
        a, b = 0.8, 1.3
        for pol in ("TE", "TM", "unpolarized"):
            forward = interface_factor(a, b, N, pol)
            # From the glass, the roles of the normal components swap and the
            # relative index inverts; in units of the glass wavenumber the
            # components are b / N and a / N.
            backward = interface_factor(b / N, a / N, 1 / N, pol)
            assert forward == pytest.approx(backward, rel=1e-14)


class TestLamellarClosedForm:
    @pytest.mark.parametrize("depth", [150.0, 500.0, 800.0])
    def test_first_orders(self, depth):
        """|G_m|^2 = (4/pi^2) sin^2(phi_m/2) for a 50% lamellar phase step,
        with phi_m the order's own phase step and the TE factor beside it."""
        period, wl = 20000.0, 500.0
        problem = Problem(
            period=period,
            coating="Glass15",
            profile=Lamellar(depth_fraction=depth / period, duty_cycle=0.5),
        )
        scan = scalar.solve(
            problem,
            Illumination(alpha_deg=0.0, gamma_deg=90.0, polarization="TE"),
            [wl],
            quadrature_points=1 << 16,
        )
        for m in (-1, 1):
            s = m * wl / period
            nc = np.sqrt(N**2 - s**2)
            phi = 2 * np.pi / wl * depth * (1.0 - nc)
            expected = (4 / np.pi**2) * np.sin(phi / 2) ** 2 * 4 * nc / (1 + nc) ** 2
            assert scan.transmission.order(m)[0] == pytest.approx(expected, rel=2e-4)


class TestConicalMount:
    def test_shallow_limit_at_the_true_angle(self):
        """The reduced index n' gives the right kinematics only if the zero
        order reaches Fresnel's transmittance at the true incidence angle,
        whose cosine is sin(gamma) cos(alpha)."""
        light = Illumination(alpha_deg=20.0, gamma_deg=50.0, polarization="unpolarized")
        scan = scalar.solve(shallow(), light, [500.0])
        theta = np.degrees(np.arccos(np.sin(np.radians(50.0)) * np.cos(np.radians(20.0))))
        assert scan.transmission.order(0)[0] == pytest.approx(
            fresnel_t(theta, N, "unpolarized"), abs=1e-6
        )

    def test_te_off_plane_falls_back_to_the_mean_and_says_so(self):
        light = Illumination(alpha_deg=20.0, gamma_deg=50.0, polarization="TE")
        scan = scalar.solve(shallow(), light, [500.0])
        assert scan.provenance.notes["transmission_factor"] == "unpolarized"
        assert any("conical mount" in w for w in scan.provenance.warnings)


class TestValidityGuards:
    def _warnings(self, period, depth, profile=Lamellar):
        problem = Problem(
            period=period,
            coating="Glass15",
            profile=profile(depth_fraction=depth / period, duty_cycle=0.5)
            if profile is Lamellar
            else profile(blaze_angle=float(np.degrees(np.arctan(depth / period)))),
        )
        scan = scalar.solve(problem, Illumination(alpha_deg=0.0, gamma_deg=90.0), [500.0])
        return scan, [w for w in scan.provenance.warnings if w.startswith("transmission")]

    def test_quiet_where_rcwa_agrees(self):
        scan, found = self._warnings(10000.0, 500.0)
        assert scan.provenance.notes["klein_cook_q"] < KLEIN_COOK_WARN
        assert found == []

    def test_thick_names_rcwa(self):
        _, found = self._warnings(2500.0, 1000.0)
        assert any("Klein-Cook" in w and "rcwa" in w for w in found)

    def test_deeper_than_pi_names_rcwa_even_when_thin(self):
        scan, found = self._warnings(10000.0, 1000.0)
        assert scan.provenance.notes["klein_cook_q"] < KLEIN_COOK_WARN
        assert any("phase depth" in w and "rcwa" in w for w in found)
        assert not any("Klein-Cook" in w for w in found)

    def test_te_in_plane_says_only_transmission_depends_on_it(self):
        scan = scalar.solve(shallow(), Illumination(alpha_deg=10.0, gamma_deg=90.0, polarization="TE"), [500.0])
        assert any("interface factor depends" in w for w in scan.provenance.warnings)
        assert scan.provenance.notes["transmission_factor"] == "TE"


class TestAgainstRCWA:
    """The section 5 gratings, at the period where RCWA needs truncation 40."""

    rcwa = get_solver("rcwa")
    light = Illumination(alpha_deg=0.0, gamma_deg=90.0, polarization="TE")

    def _both(self, depth):
        problem = Problem(
            period=2500.0,
            coating="Glass15",
            profile=Lamellar(depth_fraction=depth / 2500.0, duty_cycle=0.5),
        )
        ours = scalar.solve(problem, self.light, [500.0]).transmission
        theirs = self.rcwa.solve(problem, self.light, [500.0], truncation=40).transmission
        return ours, theirs

    @pytest.mark.parametrize(
        "depth, strong",
        # A pi step's zero order is dark in scalar theory, so its strong
        # orders are the first two; the next test prices the zero order.
        [(100.0, (-1, 0, 1)), (500.0, (-1, 1))],
    )
    def test_inside_the_guards_within_a_hundredth(self, depth, strong):
        ours, theirs = self._both(depth)
        for m in strong:
            assert ours.order(m)[0] == pytest.approx(theirs.order(m)[0], abs=0.01)

    def test_a_pi_steps_dark_zero_order_is_not_quite_dark(self):
        """Scalar theory cancels the zero order exactly at a pi step; RCWA
        leaves about 0.013 in it, from the edges. Recorded, not gated."""
        ours, theirs = self._both(500.0)
        assert ours.order(0)[0] < 1e-12
        assert 0.005 < theirs.order(0)[0] < 0.02

    def test_a_two_pi_step_misses_which_is_why_it_warns(self):
        ours, theirs = self._both(1000.0)
        assert ours.order(0)[0] - theirs.order(0)[0] > 0.04


def test_blazed_into_the_first_order_at_normal_incidence():
    """A thin prism of angle atan(lambda/((n-1) p)) sends light into +1."""
    period = 10000.0
    theta = float(np.degrees(np.arctan(500.0 / (N - 1) / period)))
    problem = Problem(period=period, coating="Glass15", profile=Blazed(blaze_angle=theta))
    tr = scalar.solve(problem, Illumination(alpha_deg=0.0, gamma_deg=90.0), [500.0]).transmission
    live = tr.orders[tr.propagating[0]]
    peak = live[np.argmax(tr.efficiency[0][tr.propagating[0]])]
    assert abs(int(peak)) == 1
    assert tr.order(int(peak))[0] > 0.9
