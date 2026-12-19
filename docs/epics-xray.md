# Bundled X-ray scattering factors (`epics:`)

`coating="epics:Au"`, `"epics:SiO2@2.2"` or any formula of the bundled
elements gives an X-ray index from 100 eV to 30 keV with no table of your own.
It is the independent-atom sum that `factors:` computes (`materials/factors.py`),
from atomic scattering factors f1 and f2 that ship in
`materials/epics_data/`. Default densities are those of `typical:` (Au, Pt,
Ni, Si, C, SiO2); give any other as `@<g/cm^3>`.

**Elements (25):** H, B, C, N, O, F, Mg, Al, Si, Ti, Cr, Fe, Co, Ni, Cu, Mo,
Ru, Rh, Pd, Ag, Ta, W, Ir, Pt, Au.

## Source and licence

The factors are adapted from **EPICS2025** (photon library EPDL2025) of
Lawrence Livermore National Laboratory, which LLNL provides under
**Creative Commons Attribution 4.0**. Unlike the `cc0:` tables, this is not
public domain: the files may be shared and changed, commercially too, as long
as LLNL is credited, the licence is linked and the changes are stated.
`epics_data/LICENSE.md` does all three and ships with the files. No public
domain X-ray source was found: NIST's FFAST (Chantler) tables are Standard
Reference Data, copyrighted under the SRD Act, and CXRO's (Henke) have no
licence.

## How they are made

`tools/epics_tables.py` reads `EPDL2025.ALL` and, for each element:

1. takes **f2** from the total photoionization cross section (MF=23,
   MT=522): f2 = E σ / (2 r_e h c);
2. takes **f1** from the Kramers–Kronig transform of that f2 over the
   library's whole range, 1 eV to 10 MeV, plus Henke's relativistic
   correction Z − (Z/82.5)^2.37;
3. samples both from 100 eV to 30 keV and thins them while linear
   interpolation in energy stays within 0.1% (f1) and 0.2% (f2).

The library's own anomalous scattering factors (MF=27, MT=505/506) are not
used. Their imaginary part reads a constant 1.05 (Au) to 1.33 (C) times the
f2 of the library's own photoionization cross sections, at every energy, and
the same amount above FFAST, so they look scaled rather than measured.

## How far they agree with Chantler's FFAST

Checked on 2026-12-19 against FFAST values read through `xraydb`, at 400
energies from 250 eV to 30 keV, leaving out 5% either side of each edge:

- **f1:** median difference 0.05 to 0.3% of Z for every element; at the 95th
  percentile within 0.1 electrons for H to Si, 0.4 to 1 for Ti to Cu, and 1 to
  4 for Mo and heavier, in their M and N edge regions.
- **f2:** typically 3 to 4% higher than FFAST above 1 keV from Mg to Au, and
  4 to 8% for B, C, N, O and F. Hydrogen's tiny f2 above 1 keV differs widely, which
  does not matter for any coating.
- **The index:** at 8047.8 eV, δ agrees within 0.3% for Au, Pt, Ni, Si, SiO2
  and C, and β runs 2 to 6% high. At 1 keV δ is within 2%. At 500 eV Au and Pt
  read 6 to 7% low in δ, close to their N edges, and Ni 19% high in β.

`tests/test_epics.py` holds the files to those FFAST values.

## Where not to use them

- **Near an absorption edge.** Independent atoms know nothing of chemistry
  or of fine structure, so within tens of eV of an edge (C K 284 eV, N K
  410 eV, O K 543 eV, the Ni and Cu L edges near 855 and 933 eV, the Si K
  edge at 1839 eV, the M and N edges of the heavy metals) the real film can
  differ a lot. Use a measured table of the film there.
- **Below 100 eV.** There are no values: the library's authors advise against
  its photoionization data below 100 eV, and one recommendation they cite
  puts the limit at 1 keV. Between 100 and 250 eV the values differ more from
  other compilations than above. This leaves the EUV (13.5 nm is 92 eV)
  uncovered.
- **Transmission through light elements above about 10 keV**, for the reason
  `materials/factors.py` gives: f2 is photoabsorption only.

## Citing

Credit LLNL's EPICS2025 (EPDL2025) and its documentation: D. E. Cullen,
IAEA-NDS-225 (2017), IAEA-NDS-228 (2019) and IAEA-NDS-242 (2023), Nuclear
Data Section, IAEA, Vienna.
