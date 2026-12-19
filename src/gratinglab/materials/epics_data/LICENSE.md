# EPICS2025 scattering factors: licence and attribution

The `.nff` files in this directory contain data adapted from **EPICS2025**,
the Electron Photon Interaction Cross Sections library (photon data:
EPDL2025), published by **Lawrence Livermore National Laboratory** at
<https://nuclear.llnl.gov/EPICS/>. LLNL provides EPICS under the
**Creative Commons Attribution 4.0 International** licence:
<https://creativecommons.org/licenses/by/4.0/>.

That licence, not gratinglab's BSD-3-Clause licence, governs these files. It
allows them to be copied, redistributed and adapted, commercially too, as long
as the credit below, a link to the licence, and a statement of the changes go
with them. Neither LLNL nor the library's authors endorse gratinglab.

**Credit.** EPICS2025 (EPDL2025), Lawrence Livermore National Laboratory;
evaluation by D. E. Cullen and co-authors. Documentation: D. E. Cullen,
*A Survey of Photon Cross Section Data for use in EPICS2017*, IAEA-NDS-225
(2017); *EPICS2017: April 2019 Status Report*, IAEA-NDS-228 (2019);
*EPICS2023: August 2023 Status Report*, IAEA-NDS-242 (2023), Nuclear Data
Section, IAEA, Vienna.

**Changes made.** These are not the library's own numbers. `f2` is computed
from its total photoionization cross sections (MF=23, MT=522) as
`f2 = E sigma / (2 r_e h c)`; `f1` is the Kramers-Kronig transform of that,
plus Henke's relativistic correction `Z - (Z/82.5)^2.37`; both are sampled
from 100 eV to 30 keV and thinned. The library's own anomalous scattering
factors (MF=27, MT=505/506) are not used. `tools/epics_tables.py` in the
gratinglab repository makes these files from `EPDL2025.ALL`, and
`metadata.json` beside them records the same.

**No warranty.** LLNL provides EPICS as is; see <https://www.llnl.gov/disclaimer>.
These adapted files carry no warranty either.
