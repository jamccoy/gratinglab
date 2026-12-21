"""A ruled blazed grating in Littrow, the app's "ruled" example.

1200 grooves/mm, blazed at 17.5 degrees, set in Littrow for order +1 at
500 nm, where that order goes straight back along the incoming light. The
grating then stays at that angle and the wavelength is scanned from 350 to
900 nm, as in a spectrometer. ``Illumination.littrow`` finds the angle.

No coating is named, so the efficiencies are relative to a perfect
reflector, as the gratinglab app shows them; ``coating="cc0:Al"`` makes them
absolute. The example row in the app loads this grating.

Run it:  python examples/06_blazed_littrow.py
"""

import numpy as np

from gratinglab import Blazed, Illumination, Problem, solve

problem = Problem(period=1e6 / 1200, profile=Blazed(blaze_angle=17.5))
illumination = Illumination.littrow(1, 500.0, problem.period)  # in plane, order +1
print(f"Littrow angle for 500 nm: {illumination.alpha_deg:.2f} deg")

wavelengths = np.linspace(350.0, 900.0, 111)  # nm
scan = solve(problem, illumination, wavelengths, method="scalar")

first = scan.order(1)
best = int(np.argmax(first))
print(f"order +1 peaks at {wavelengths[best]:.0f} nm with efficiency {first[best]:.3f}")
# In Littrow the blaze condition is a mirror reflection off the facet.
print(f"Littrow blaze wavelength 2 p sin(blaze): "
      f"{2 * problem.period * np.sin(np.radians(17.5)):.0f} nm")
