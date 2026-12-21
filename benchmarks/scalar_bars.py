"""Free-standing bars: the scalar solver against RCWA, for the #83 design.

Produces the tables in ``docs/theory/scalar-transmission.md`` §9. Run from the
repository root::

    python benchmarks/scalar_bars.py           # all three tables, ~1 min
    python benchmarks/scalar_bars.py --xray    # the gold bars only

Both solvers are the package's own, through ``Problem.support``:

``xray``
    HETG-like gold bars, period 200 nm, height 500 nm, duty 0.5, at 1.24 and
    2.48 nm, bare and on 1000 nm of polyimide; epics: optical constants.
``angle``
    the same gold bars at 1.24 nm, tilted in plane, against the walk-off
    depth tan(alpha) / (bar width).
``glass``
    lossless n = 1.5 bars at 500 nm, period 10 um, three heights, TE and TM,
    at 0 and 20 degrees. The table is written to a temporary folder named by
    ``GRATINGLAB_MATERIALS``, so your own library is not read or changed.
"""

from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path

import numpy as np

POLYIMIDE = "epics:C22H10N2O5@1.42"


def problem(coating, period, height, membrane=None):
    from gratinglab import FreeStanding, Lamellar, Membrane, Problem

    return Problem(
        period=period,
        profile=Lamellar(depth_fraction=height / period, duty_cycle=0.5),
        coating=coating,
        support=FreeStanding(
            membrane=None if membrane is None else Membrane(material=membrane, thickness=1000.0)
        ),
    )


def light(alpha=0.0, polarization="TE"):
    from gratinglab import Illumination

    return Illumination(alpha_deg=alpha, gamma_deg=90.0, polarization=polarization)


def xray(scalar, rcwa) -> None:
    print("Gold bars, normal incidence, TE: transmitted, rcwa / scalar")
    for wavelength in (1.24, 2.48):
        for membrane in (None, POLYIMIDE):
            p = problem("epics:Au", 200.0, 500.0, membrane)
            ref = rcwa.solve(p, light(), [wavelength], truncation=240).transmission
            ours = scalar.solve(p, light(), [wavelength]).transmission
            label = f"{wavelength} nm" + (", on 1000 nm polyimide" if membrane else "")
            cells = "  ".join(
                f"{m:+d} {ref.order(m)[0]:.5f}/{ours.order(m)[0]:.5f}" for m in (0, 1, 2, 3)
            )
            print(f"  {label:32s} {cells}")


def angle(scalar, rcwa) -> None:
    print("\nGold bars at 1.24 nm, tilted: rcwa / scalar")
    p = problem("epics:Au", 200.0, 500.0)
    for alpha in (0.0, 1.0, 2.0, 3.0, 5.0, 10.0):
        ref = rcwa.solve(p, light(alpha), [1.24], truncation=240).transmission
        ours = scalar.solve(p, light(alpha), [1.24]).transmission
        walk = 500.0 * np.tan(np.radians(alpha)) / 100.0
        print(
            f"  alpha {alpha:4.1f}  walk-off {walk:4.2f}"
            f"  0: {ref.order(0)[0]:.5f}/{ours.order(0)[0]:.5f}"
            f"  +1: {ref.order(1)[0]:.5f}/{ours.order(1)[0]:.5f}"
        )


def glass(scalar, rcwa) -> None:
    print("\nGlass bars n = 1.5, 500 nm, period 10 um: rcwa / scalar")
    for polarization in ("TE", "TM"):
        for height in (500.0, 600.0, 700.0):
            for alpha in (0.0, 20.0):
                p = problem("Glass15", 10000.0, height)
                ill = light(alpha, polarization)
                r = rcwa.solve(p, ill, [500.0], truncation=90)
                s = scalar.solve(p, ill, [500.0])
                cells = "  ".join(
                    f"T{m:+d} {r.transmission.order(m)[0]:.4f}/{s.transmission.order(m)[0]:.4f}"
                    for m in (-1, 0, 1)
                )
                print(
                    f"  {polarization} h {height:4g} alpha {alpha:+3g}  {cells}"
                    f"  R {r.total[0]:.4f}/{s.total[0]:.4f}"
                )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--xray", action="store_true", help="the gold bars only")
    args = parser.parse_args()

    folder = Path(tempfile.mkdtemp(prefix="gratinglab-bench-"))
    (folder / "Glass15.nk").write_text(
        "# constant index, for benchmarks/scalar_bars.py\n"
        "wavelength (nm), n, k\n300, 1.5, 0.0\n800, 1.5, 0.0\n",
        encoding="utf-8",
    )
    os.environ["GRATINGLAB_MATERIALS"] = str(folder)

    from gratinglab import get_solver

    scalar, rcwa = get_solver("scalar"), get_solver("rcwa")
    xray(scalar, rcwa)
    if not args.xray:
        angle(scalar, rcwa)
        glass(scalar, rcwa)


if __name__ == "__main__":
    main()
