"""A soft X-ray grating in the extreme off-plane mount, the app's "soft X-ray" example.

A gold grating, 6000 grooves/mm, blazed at 25 degrees. The light grazes the
grooves at 2 degrees and is turned 25 degrees about the normal, which is the
off-plane Littrow mount for this blaze, and the scan runs from 2 to 8 nm.
Order +1 is blazed where m lambda = 2 p sin(graze) sin(blaze).

The coating is ``typical:Au``, the built-in approximate X-ray model, so no
table is needed and the efficiencies are absolute. The app carries no X-ray
data, so its "soft X-ray" example shows the same grating relative to a
perfect reflector.

Run it:  python examples/09_soft_xray_offplane.py
"""

import numpy as np

from gratinglab import Blazed, Illumination, Problem, solve

problem = Problem(period=1e6 / 6000, profile=Blazed(blaze_angle=25.0), coating="typical:Au")
illumination = Illumination.offplane(graze=2.0, azimuth=25.0)

blaze = 2 * problem.period * np.sin(np.radians(2.0)) * np.sin(np.radians(25.0))
print(f"Littrow blaze wavelength for order +1: {blaze:.2f} nm")

wavelengths = np.linspace(2.0, 8.0, 61)  # nm
scan = solve(problem, illumination, wavelengths, method="scalar")

first = scan.order(1)
best = int(np.argmax(first))
print(f"order +1 peaks at {wavelengths[best]:.1f} nm with efficiency {first[best]:.3f}")
print(f"specular (order 0) there: {scan.order(0)[best]:.3f}")
