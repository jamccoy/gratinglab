# Bundled CC0 optical constants

Seven tables ship with the package, ultraviolet to infrared, for the metals
and dielectrics a grating is usually coated with. They come from the
[refractiveindex.info](https://refractiveindex.info) database, which is
dedicated to the public domain under
[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/), and they are
reached only by a `cc0:` name:

```python
from gratinglab import Problem, materials

problem = Problem(period=1000.0, profile=..., coating="cc0:Au")
materials.lookup("cc0:Al")              # an OpticalConstants, like any table
n, k = materials.cc0.nk("Ag", 633.0)    # interpolated n and k, wavelength in nm
materials.cc0.available()               # the seven names
materials.cc0.metadata("Pt")            # dataset, paper, range, resampling
```

A plain `coating="Au"` still means a table in your own library and still
refuses when there is none: `materials.available()` does not list these, and
nothing falls back to them. A result made with one carries the `cc0:` name,
and its provenance names the dataset.

## The tables

| Name | Dataset | Sample | Range, µm | Points |
|---|---|---|---|---|
| `cc0:Al` | Rakić 1995, [Appl. Opt. 34, 4755](https://doi.org/10.1364/AO.34.004755) | evaporated films | 0.2 to 25 | 50 |
| `cc0:Au` | Olmon et al. 2012, [Phys. Rev. B 86, 235147](https://doi.org/10.1103/PhysRevB.86.235147) | evaporated | 0.3 to 24.93 | 59 |
| `cc0:Ag` | Yang et al. 2015, [Phys. Rev. B 91, 235137](https://doi.org/10.1103/PhysRevB.91.235137) | template-stripped | 0.27 to 24.92 | 43 |
| `cc0:Pt` | Tselin et al. 2024, [Phys. Rev. B 110, 195130](https://doi.org/10.1103/PhysRevB.110.195130) | 80 nm e-beam film on quartz | 0.2 to 3.5 | 39 |
| `cc0:MgF2` | Franta et al. 2017, [Appl. Surf. Sci. 421, 424](https://doi.org/10.1016/j.apsusc.2016.09.149) | 134 nm e-beam film | 0.2 to 25 | 113 |
| `cc0:SiO2` | Franta et al. 2016, [Proc. SPIE 9890, 989014](https://doi.org/10.1117/12.2227580) | 878 nm e-beam film, deposited at 25 °C | 0.2 to 25 | 191 |
| `cc0:fused-silica` | Franta et al. 2016, same paper | 0.405 mm Lithosil Q2 plate | 0.2 to 25 | 251 |

Each range is the requested 0.2 to 25 µm cut to where the dataset stops; the
gold and silver measurements begin at 0.3 and 0.27 µm, and the platinum one
ends at 3.5 µm. Nothing is extrapolated: a wavelength outside the range
raises, as it does for any table.

`cc0:SiO2` and `cc0:MgF2` are films, the form a coating takes, and
`cc0:fused-silica` is bulk glass, for a substrate. The film and the plate are
not the same material optically: at 633 nm the film's n is 1.475 against the
plate's 1.459.

## Files

`src/gratinglab/materials/cc0_data/<Name>.csv` holds the table as
`wavelength (um), n, k`, the plain format `materials.from_nk_file` reads, so
one can be copied into your own library and edited. `<Name>.json` beside it
records the dataset's path in the database, the commit it was taken from, the
paper and its DOI, the sample, the licence, the database citation, both
ranges, and how it was resampled.

## Resampling

The source tables carry up to 2,099 points in this range. Each was thinned to
a grid on which linear interpolation, the interpolation every table here
uses, keeps

- normal-incidence reflectance from vacuum within 0.001 (0.1 point) of the
  source, and
- the complex index `n + ik` within 0.001 of the source where |N| is near 1,
  and within 0.1% where it is larger,

at every source point and every midpoint between two. The second condition is
the one that sets most of the grid. Reflectance alone is a weak constraint on
a glass, where 0.006 in n near 1.46 moves reflectance by 0.04 points, and on
a metal in the infrared, where reflectance sits near 99% whatever n does;
oblique facets and layer phases are not so forgiving. With the reflectance
condition alone, fused silica came out 0.006 high in n at 633 nm.

The largest errors reached are in each `.json`: 0.08 points in reflectance
(MgF2) and 0.0009 in the index (MgF2 and both silicas). `tools/cc0_tables.py` regenerates all
fourteen files from a clone of
[refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database)
and checks the written files against the full source before reporting.

## Where the sources disagree

A table is one laboratory's sample, and the spread between laboratories is
larger than the resampling error by two orders of magnitude. The figures
below are normal-incidence reflectance, in percent, from other datasets in
the same database, read at a handful of wavelengths rather than swept, and
measured on 2026-12-18 at the commit the `.json` files name.

**Gold**, near its interband edge at about 0.5 µm. Evaporated,
template-stripped and single-crystal gold from Olmon agree within 1.6 points,
and Johnson and Christy (1972) and McPeak (2015) within 3 points below
0.5 µm. On the rising edge Johnson and Christy sits 4 to 5 points lower than
Olmon: 63.5 against 67.9 at 0.52 µm, 79.2 against 83.8 at 0.55 µm. Werner
(2009) differs by 24 to 35 points from 0.45 to 0.48 µm. Above 0.8 µm all but
Werner agree within a point.

**Silver**, near its plasma minimum at about 0.32 µm. Yang, Johnson and
Christy, McPeak and Babar (2015) agree within 7.5 points there and within 5
points from 0.35 µm. Ciesielski (2017) is 20 points lower than Yang at
0.33 µm and 23 at 0.35 µm, and Werner is further off still.

**Platinum** is where the choice matters most. Tselin (2024) reads 6 to 11
points above Rakić's 1998 Lorentz-Drude fit from 0.25 to 2 µm (65.7 against
55.7 at 0.4 µm, 80.8 against 73.8 at 1 µm) and 12 to 20 points below Werner
from 0.5 to 2 µm (71.2 against 90.8 at 0.5 µm). Werner's own DFT calculation
agrees with Tselin within about 2 points from 0.25 µm. A platinum efficiency
is therefore known to about 10 to 20 points of reflectance from the choice of
coating data alone, before anything about the grooves.

The dielectrics have no such spread in n: Franta's fused silica is within
0.0003 of Malitson's Sellmeier from 0.25 to 2 µm, and the resampled table
within 0.0015 across the visible (1.4585 against 1.4570 at 633 nm).

For a result that has to match a measured grating, measure the coating, or
pick the dataset whose sample is closest to yours, and put it in your library.

## Licence and citation

The database is CC0, so the tables carry no condition, and gratinglab's own
BSD-3 licence does not apply to them. They are still other people's
measurements. Work using one should cite the paper in its `.json` and the
database:

> M. N. Polyanskiy, *Refractiveindex.info database of optical constants*,
> Sci. Data **11**, 94 (2024). <https://doi.org/10.1038/s41597-023-02898-2>
