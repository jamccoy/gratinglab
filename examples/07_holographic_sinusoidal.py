"""A holographic (sinusoidal) grating, the app's "holographic" example.

1800 grooves/mm with grooves a quarter of a period deep (139 nm), lit in
plane at 15 degrees from the normal across the visible.

No coating is named, so the efficiencies are relative to a perfect
reflector. A real holographic grating polarizes strongly, which scalar
theory cannot show: for TE and TM, name a coating (``coating="cc0:Al"``) and
solve with ``method="rcwa"``, as 02_compare_solvers.py does.

Run it:  python examples/07_holographic_sinusoidal.py
"""

import numpy as np

from gratinglab import Illumination, Problem, Sinusoidal, solve

problem = Problem(period=1e6 / 1800, profile=Sinusoidal(depth_fraction=0.25))
illumination = Illumination.classical(alpha=15.0)
print(f"groove depth: {problem.depth:.0f} nm")

wavelengths = np.linspace(400.0, 700.0, 61)  # nm
scan = solve(problem, illumination, wavelengths, method="scalar")

row = scan.at(550.0)
print("at 550 nm:")
for order in row.propagating_orders:
    print(f"  order {order:+d}: {row[int(order)]:.3f}")
