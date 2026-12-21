"""A lamellar (binary) grating with no zeroth order, the app's "lamellar" example.

A 1000 nm period with rectangular grooves 158.2 nm deep and a half duty
cycle, at normal incidence. The depth is a quarter of 632.8 nm, so there the
light from the ridges and from the trenches arrives half a wave apart and
the specular, zeroth order cancels: the light goes into the odd orders.

No coating is named, so the efficiencies are relative to a perfect
reflector.

Run it:  python examples/08_lamellar.py
"""

import numpy as np

from gratinglab import Illumination, Lamellar, Problem, solve

problem = Problem(period=1000.0, profile=Lamellar(depth_fraction=0.1582, duty_cycle=0.5))
illumination = Illumination.classical(alpha=0.0)

wavelengths = np.linspace(450.0, 900.0, 91)  # nm
scan = solve(problem, illumination, wavelengths, method="scalar")

zeroth = scan.order(0)
dark = int(np.argmin(zeroth))
print(f"zeroth order is darkest at {wavelengths[dark]:.0f} nm: {zeroth[dark]:.4f}")
print(f"order +1 there: {scan.order(1)[dark]:.3f}, order -1: {scan.order(-1)[dark]:.3f}")
