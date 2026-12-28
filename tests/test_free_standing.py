"""Free-standing bars (``Problem.support``), slice 2 of the #83 design.

What holds the numbers, none of it the scalar solver's own code:

- RCWA on a structure with a closed form: "bars" of vacuum on a membrane are
  the membrane alone, which the Airy formula written out here gives;
- the lamellar closed form |G_+-1|^2 = (4/pi^2) sin^2(phi/2), on glass bars
  at a Fabry-Perot resonance, where a bar transmits fully;
- RCWA, on the gratings of docs/theory/scalar-transmission.md section 9.

Material tables are written into a temporary GRATINGLAB_MATERIALS, so a user
library is neither read nor changed. The gold and polyimide come from the
bundled epics: factors.
"""

from __future__ import annotations

import numpy as np
import pytest

from gratinglab import (
    Blazed,
    ConformalLayer,
    FreeStanding,
    Illumination,
    Lamellar,
    Membrane,
    Problem,
    Sinusoidal,
    get_solver,
)
from gratinglab.solvers.base import UnsupportedConfiguration

scalar = get_solver("scalar")
rcwa = get_solver("rcwa")

POLYIMIDE = "epics:C22H10N2O5@1.42"


@pytest.fixture(autouse=True)
def tables(tmp_path, monkeypatch):
    for name, n in (("Glass15", 1.5), ("Vacuum1", 1.0)):
        (tmp_path / f"{name}.nk").write_text(
            f"wavelength (nm), n, k\n100, {n}, 0.0\n3000, {n}, 0.0\n", encoding="utf-8"
        )
    monkeypatch.setenv("GRATINGLAB_MATERIALS", str(tmp_path))


def light(alpha=0.0, polarization="TE", gamma=90.0):
    return Illumination(alpha_deg=alpha, gamma_deg=gamma, polarization=polarization)


def bars(coating, period, height, duty=0.5, membrane=None):
    return Problem(
        period=period,
        profile=Lamellar(depth_fraction=height / period, duty_cycle=duty),
        coating=coating,
        support=FreeStanding(membrane=membrane),
    )


def shaped(coating, period, profile):
    return Problem(period=period, profile=profile, coating=coating, support=FreeStanding())


def gold(membrane=None):
    """HETG-like: gold bars 500 nm tall on a 200 nm period."""
    return bars("epics:Au", 200.0, 500.0, membrane=membrane)


def airy_power(n, d, wavelength):
    """Normal-incidence power transmittance of a slab in vacuum, written out."""
    r = (1 - n) / (1 + n)
    e = np.exp(2j * np.pi / wavelength * n * d)
    return abs((1 - r**2) * e / (1 - r**2 * e**2)) ** 2


class TestTheProblem:
    def test_unset_keeps_the_ridges_on_a_substrate(self):
        assert Problem(period=500.0, profile=Lamellar(depth_fraction=0.1)).support is None

    def test_it_round_trips(self):
        problem = gold(Membrane(material=POLYIMIDE, thickness=1000.0))
        assert Problem.model_validate_json(problem.model_dump_json()) == problem

    def test_a_substrate_is_refused(self):
        with pytest.raises(ValueError, match="no substrate"):
            Problem(
                period=200.0,
                profile=Lamellar(depth_fraction=2.5),
                coating="epics:Au",
                substrate="epics:Si",
                support=FreeStanding(),
            )

    def test_the_bars_must_be_named(self):
        with pytest.raises(ValueError, match="bar material as coating"):
            Problem(period=200.0, profile=Lamellar(depth_fraction=2.5), support=FreeStanding())

    @pytest.mark.parametrize("name", ["integral", "cmethod"])
    def test_a_single_interface_solver_refuses_it(self, name):
        problem = bars("Glass15", 10000.0, 600.0)
        with pytest.raises(UnsupportedConfiguration, match="free-standing"):
            get_solver(name).solve(problem, light(), [500.0])


class TestRcwa:
    def test_vacuum_bars_on_a_membrane_are_the_membrane(self):
        """Nothing diffracts, and the zero order is the Airy slab."""
        # 2100 nm, not 2000: at 500 nm a 2000 nm period sends orders +-4 out
        # exactly at grazing, a Rayleigh anomaly.
        problem = bars("Vacuum1", 2100.0, 300.0, membrane=Membrane(material="Glass15", thickness=400.0))
        scan = rcwa.solve(problem, light(), [500.0], truncation=20)
        through = scan.transmission
        assert through.order(0)[0] == pytest.approx(airy_power(1.5, 400.0, 500.0), abs=1e-12)
        assert through.total[0] == pytest.approx(through.order(0)[0], abs=1e-12)
        assert scan.total[0] + through.total[0] == pytest.approx(1.0, abs=1e-12)

    def test_lossless_bars_conserve_energy(self):
        scan = rcwa.solve(bars("Glass15", 10000.0, 600.0), light(20.0, "TM"), [500.0], truncation=90)
        assert scan.total[0] + scan.transmission.total[0] == pytest.approx(1.0, abs=1e-10)
        assert scan.absorption[0] == pytest.approx(0.0, abs=1e-10)

    def test_the_membrane_absorbs_and_is_recorded(self):
        bare = rcwa.solve(gold(), light(), [1.24], truncation=240)
        backed = rcwa.solve(gold(Membrane(material=POLYIMIDE, thickness=1000.0)), light(), [1.24], truncation=240)
        assert backed.absorption[0] > bare.absorption[0]
        assert "on epics:C22H10N2O5@1.42 1000 nm" in backed.provenance.notes["support"]

    @pytest.mark.parametrize("polarization", ["TE", "TM"])
    def test_an_order_running_along_the_membrane_is_solved(self, polarization, tmp_path):
        """400 nm on a 200 nm period: orders +-1 run along a membrane of index
        2. Only that wavelength used to stop in TE, with "Singular matrix"."""
        (tmp_path / "Film2.nk").write_text(
            "wavelength (nm), n, k\n100, 2.0, 0.0\n3000, 2.0, 0.0\n", encoding="utf-8"
        )
        problem = bars("Glass15", 200.0, 100.0, membrane=Membrane(material="Film2", thickness=100.0))
        wavelengths = [399.9996, 400.0, 400.0004]
        scan = rcwa.solve(problem, light(polarization=polarization), wavelengths, truncation=10)
        before, on, after = scan.order(0)
        assert on == pytest.approx(0.5 * (before + after), abs=2e-9)
        assert scan.total + scan.transmission.total == pytest.approx(1.0, abs=2e-9)

    def test_layers_on_bars_are_refused(self):
        problem = gold().model_copy(update={"layers": (ConformalLayer(material="epics:Ni", thickness=5.0),)})
        with pytest.raises(UnsupportedConfiguration, match="layers on free-standing"):
            rcwa.solve(problem, light(), [1.24], truncation=240)


class TestScalarClosedForm:
    def test_a_resonant_pi_grating_puts_4_over_pi2_in_each_first_order(self):
        """n h / lambda = 1.5, so a bar transmits fully, and phi = k (n - 1) h = pi.

        Each first order carries the flux factor |cos beta_1| / cos alpha too.
        """
        scan = scalar.solve(bars("Glass15", 10000.0, 500.0), light(), [500.0], quadrature_points=1 << 14)
        through = scan.transmission
        cos_beta = np.sqrt(1.0 - (500.0 / 10000.0) ** 2)
        for m in (-1, 1):
            assert through.order(m)[0] == pytest.approx(4 / np.pi**2 * cos_beta, rel=1e-6)
        assert through.order(0)[0] == pytest.approx(0.0, abs=1e-12)
        assert scan.total[0] == pytest.approx(0.0, abs=1e-12)  # a resonant slab reflects nothing

    def test_gaps_alone_transmit_everything(self):
        """Bars of vacuum: a column is vacuum whatever its "thickness"."""
        scan = scalar.solve(bars("Vacuum1", 2100.0, 300.0), light(), [500.0])
        assert scan.transmission.order(0)[0] == pytest.approx(1.0, abs=1e-12)
        assert scan.total[0] == pytest.approx(0.0, abs=1e-12)


GLASS_GRID = [
    (h, alpha, pol)
    for h in (500.0, 600.0, 700.0)
    for alpha in (0.0, 20.0)
    for pol in ("TE", "TM")
]


class TestScalarAgainstRcwa:
    @pytest.mark.parametrize(("height", "alpha", "polarization"), GLASS_GRID)
    def test_glass_first_orders_within_0_015(self, height, alpha, polarization):
        """Section 9's grid: the worst first order measured 0.0117 off."""
        problem = bars("Glass15", 10000.0, height)
        illumination = light(alpha, polarization)
        ours = scalar.solve(problem, illumination, [500.0]).transmission
        ref = rcwa.solve(problem, illumination, [500.0], truncation=90).transmission
        for m in (-1, 1):
            assert ours.order(m)[0] == pytest.approx(ref.order(m)[0], abs=0.015)

    def test_gold_first_order_within_2_5_percent(self):
        ours = scalar.solve(gold(), light(), [1.24]).transmission
        ref = rcwa.solve(gold(), light(), [1.24], truncation=240).transmission
        assert ours.order(1)[0] == pytest.approx(ref.order(1)[0], rel=0.025)

    def test_the_membrane_factor_matches_rcwa(self):
        """RCWA's ratio with and without the membrane, against the scalar one."""
        membrane = Membrane(material=POLYIMIDE, thickness=1000.0)
        ratios = []
        for solve in (
            lambda p: scalar.solve(p, light(), [1.24]),
            lambda p: rcwa.solve(p, light(), [1.24], truncation=240),
        ):
            ratios.append(
                solve(gold(membrane)).transmission.order(1)[0] / solve(gold()).transmission.order(1)[0]
            )
        assert ratios[0] == pytest.approx(ratios[1], rel=1e-3)


class TestScalarOtherShapes:
    """Section 9's second sweep: conical mounts and bars that are not lamellar."""

    def test_a_sawtooth_blazes_into_the_order_rcwa_does(self):
        """An asymmetric bar is what exposes the handedness of t (conventions §3).

        Glass bars 1000 nm tall, a sawtooth over 10 um at 500 nm: RCWA puts
        0.878 into -1 and 0.001 into +1. With the kernel's sign reversed the
        scalar model put its 0.92 into +1.
        """
        problem = shaped("Glass15", 10000.0, Blazed(blaze_angle=np.degrees(np.arctan(0.1))))
        ours = scalar.solve(problem, light(), [500.0]).transmission
        ref = rcwa.solve(problem, light(), [500.0], truncation=90, slices=80).transmission
        assert ref.order(-1)[0] > 0.8 and ref.order(1)[0] < 0.01
        assert ours.order(-1)[0] == pytest.approx(ref.order(-1)[0], abs=0.05)
        assert ours.order(1)[0] < 0.01

    def test_a_glass_sinusoid_matches_rcwa_in_every_order(self):
        problem = shaped("Glass15", 10000.0, Sinusoidal(depth_fraction=0.06))
        ours = scalar.solve(problem, light(), [500.0]).transmission
        ref = rcwa.solve(problem, light(), [500.0], truncation=90, slices=80).transmission
        for m in (-2, -1, 0, 1, 2):
            assert ours.order(m)[0] == pytest.approx(ref.order(m)[0], abs=0.003)

    def test_a_conical_mount_keeps_the_unpolarized_first_orders(self):
        """Glass at gamma 45: 0.2013 in RCWA, 0.2009 here."""
        problem = bars("Glass15", 10000.0, 600.0)
        illumination = light(polarization="unpolarized", gamma=45.0)
        ours = scalar.solve(problem, illumination, [500.0]).transmission
        ref = rcwa.solve(problem, illumination, [500.0], truncation=90).transmission
        for m in (-1, 1):
            assert ours.order(m)[0] == pytest.approx(ref.order(m)[0], abs=0.003)


class TestScalarGuards:
    def warnings(self, problem, illumination, wavelength):
        return " ".join(scalar.solve(problem, illumination, [wavelength]).provenance.warnings)

    def test_the_zero_order_is_always_flagged(self):
        assert "zero order is the least reliable" in self.warnings(gold(), light(), 1.24)

    def test_walk_off_warns_past_two_degrees(self):
        assert "walks" not in self.warnings(gold(), light(1.0), 1.24)
        assert "walks" in self.warnings(gold(), light(2.0), 1.24)

    def test_tall_bars_warn_on_klein_cook(self):
        assert "Klein-Cook" not in self.warnings(gold(), light(), 1.24)
        assert "Klein-Cook" in self.warnings(gold(), light(), 2.48)

    def test_phase_depth_warns_on_lossless_bars_only(self):
        assert "phase difference" in self.warnings(bars("Glass15", 10000.0, 2000.0), light(), 500.0)
        # 1.7 pi through gold at 1.24 nm, but the bars pass 1% and the first
        # orders still agree with RCWA, so it is not flagged.
        assert "phase difference" not in self.warnings(gold(), light(), 1.24)

    def test_a_conical_mount_takes_the_mean_and_says_so(self):
        text = self.warnings(gold(), light(0.0, "TE", gamma=60.0), 1.24)
        assert "unpolarized mean, not TE" in text

    def test_roughness_is_refused(self):
        problem = gold().model_copy(update={"roughness": 1.0})
        with pytest.raises(UnsupportedConfiguration, match="roughness"):
            scalar.solve(problem, light(), [1.24])

    def test_horizon_visibility_is_refused(self):
        with pytest.raises(UnsupportedConfiguration, match="visibility"):
            scalar.solve(gold(), light(), [1.24], visibility="horizon")

    def test_progress_keeps_the_contract(self):
        calls = []
        scalar.solve(gold(), light(), [1.24, 2.48], progress=lambda d, t: calls.append((d, t)))
        assert calls == [(0, 2), (1, 2), (2, 2)]
