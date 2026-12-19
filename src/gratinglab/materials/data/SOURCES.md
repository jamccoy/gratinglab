# Optical constants: none here, and where to get them

This directory holds no tables, in the repository or in a release, so no
plain name such as `coating="Au"` resolves on install. gratinglab commits
only data that is its own or in the public domain. CXRO's site states no
data licence, so none of its tables is committed.

refractiveindex.info's files are dedicated to the public domain under CC0,
and seven of them ship beside this directory, in `../cc0_data/`, reached only
as `coating="cc0:<Name>"`: Al, Au, Ag, Pt, MgF2 and SiO2 films, and fused
silica, ultraviolet to infrared. They are other people's measurements, so
each carries a `.json` naming its paper, and `docs/cc0-materials.md` lists
them and where the sources disagree. They live under their own prefix so
that this directory staying empty still means what it did.

For X-rays, `../epics_data/` ships atomic scattering factors for 25 elements,
100 eV to 30 keV, reached only as `coating="epics:<formula>[@<density>]"`.
They are adapted from LLNL's EPICS2025 photon library, which LLNL licenses
under Creative Commons Attribution 4.0. That is the one bundled source that is
not public domain: it may be shared and changed so long as LLNL is credited,
the licence is linked and the changes are stated, which
`../epics_data/LICENSE.md` does and which must travel with the files. No
public domain X-ray source was found: NIST's FFAST tables are Standard
Reference Data under the SRD Act, and CXRO's have no licence.

Until 2026-11-11 the repository carried one, `Au.txt`: a verbatim CXRO/Henke
export of gold, 200 eV to 2 keV in 500 points, used by the test suite. It never
shipped in a wheel or sdist, and it remains in the git history and in the
source archives GitHub generates for releases up to 0.3.3. The suite now uses
an invented gold-sized table, `tests/data/materials/Au.txt`, written by
`make_au.py` beside it, and `coating="Au"` resolves to that file only inside
the tests.

An install therefore starts with no materials, and `lookup` refuses with a
message naming the way out. The one exception is not a table:
`coating="typical:Au"` and its siblings are an approximate X-ray model computed
from physical facts (atomic numbers and weights, core-level binding energies
from the X-ray Data Booklet, first ionization energies, densities), each stated
with its source in `materials/typical.py`. See `docs/typical-materials.md`. Nothing in `gratinglab` requires a table to exist;
`test_an_empty_data_directory_is_a_supported_state` holds it to that, and
`test_the_package_data_directory_has_no_table` holds this directory empty.

## Adding a material

Put the table in your own library, `~/.gratinglab/materials` or a directory
named in `GRATINGLAB_MATERIALS`, as `<Name>.txt` for a CXRO export, `<Name>.yml`
for a refractiveindex.info file, `<Name>.ari` for PCGrate's format, or
`<Name>.nk` / `<Name>.csv` for plain `wavelength, n, k` columns of your own,
whose header names the wavelength unit (see `materials/nk.py`). That is
searched before this directory, survives an upgrade, and is never published.
See `materials/__init__.py`.

| Kind | Where | Range |
|---|---|---|
| CXRO/Henke export | <https://henke.lbl.gov/optical_constants/>, `getdb2.html`, one material, energy scan | X-ray |
| refractiveindex.info | <https://refractiveindex.info>, the YAML file for a dataset | ultraviolet to infrared |
| CXRO atomic scattering factors, one element per file, saved as `<Symbol>.nff` | <https://henke.lbl.gov/optical_constants/asf.html> | X-ray, for `coating="factors:<formula>@<density>"` |

A table you add is governed by whoever published it, not by gratinglab's
licence.

## Citation

Work using the `epics:` factors should credit LLNL's EPICS2025 (EPDL2025) and
its documentation, D. E. Cullen, IAEA-NDS-225 (2017), IAEA-NDS-228 (2019) and
IAEA-NDS-242 (2023), as `epics_data/LICENSE.md` sets out.

Work using CXRO tables should cite the compilation behind them:

> B.L. Henke, E.M. Gullikson, and J.C. Davis, *X-ray interactions:
> photoabsorption, scattering, transmission, and reflection at E = 50–30000 eV,
> Z = 1–92*, Atomic Data and Nuclear Data Tables **54** (2), 181–342 (1993).
