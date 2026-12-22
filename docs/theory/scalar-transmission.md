# Scalar transmission: the design (#83)

**Status: slice 1 released in 0.6.0 (2026-12-20).** `ScalarSolver`
fills `EfficiencyScan.transmission` for a relief cut into a lossless coating,
in `src/gratinglab/solvers/_scalar_transmission.py`, with the choices recorded
in §7. Slice 2, free-standing bars, is implemented and not yet released:
`Problem.support`, solved by `ScalarSolver` in
`src/gratinglab/solvers/_scalar_bars.py` and by RCWA, with its measurements
and decisions in §9. The draft below was
written on 2026-11-20 and answers the three open questions in issue #83 and
records the measurements they rest on.
The app half is magmacrunch-media/gratinglab#44, which draws transmitted
orders today and has no efficiency to give them.

## 1. Two axes, not one

A transmission grating is not one problem for a scalar model. Two questions
decide what scalar theory can say about it:

- **Continuous relief or discrete bars.** A relief cut into a substrate
  (a blazed or holographic grating in glass) has one interface, and the light
  ends up in the substrate. Bars standing free in vacuum, perhaps on a thin
  support membrane (an X-ray phase grating, HETG-style bars), have two
  interfaces per bar, and the light ends up back in vacuum. The phase profile
  is similar. The flux factor, the material each one needs, and what
  `Problem` has to express are all different.
- **Thin or thick: can propagation inside the groove region be neglected?**
  A thin element changes the phase at a single plane and nothing else. A thick
  one makes the ray cross the structure on a slant, refract, guide or reflect
  off sidewalls inside it, and the orders couple to each other on the way
  through (the Bragg regime). Scalar theory is a thin-element theory, so thick
  is not a model choice. It is the boundary of the method.

| | thin | thick |
|---|---|---|
| **continuous relief** | slice 1: scalar, checkable against RCWA today | RCWA / C-method only |
| **discrete bars** | slice 2: scalar and RCWA, `Problem.support` (§9) | RCWA only (e.g. CAT gratings) |

### Thin versus thick, measured: the Klein–Cook parameter

The usual criterion is Klein and Cook's

```
Q = 2 π λ h / (n Λ²)
```

where h is the groove depth, Λ the period and n the index of the medium the
light crosses the grooves in. Q ≪ 1 is thin (Raman–Nath), Q ≫ 1 is thick
(Bragg). It reads correctly on both of our home regimes:

| grating | λ | h | Λ | Q | regime |
|---|---|---|---|---|---|
| HETG-like bars | 1 nm | 500 nm | 200 nm | 0.08 | thin, scalar applies |
| CAT grating | 2 nm | 4 µm | 200 nm | 1.3 | thick, which is how it blazes: sidewall reflection |
| relief in glass, below | 500 nm | 1 µm | 2.5 µm | 0.34 | already failing |
| relief in glass, below | 500 nm | 1 µm | 10 µm | 0.021 | thin |

In a conical mount the reduced wavelength λ / sin γ goes in place of λ, the
same reduction `_REDUCED_RATIO_WARN` already makes.

Note that **thin is not the same as "neglect refraction"**. A single relief
interface still refracts. The thin approximation neglects what happens inside
the groove region, not the bend at the boundary. §2 is about that bend.

## 2. Which phase: does the order's direction enter?

Two thin-element phases are available for a relief between vacuum and a
substrate of index n. Order m leaves at β_m inside the substrate, from the
grating equation of [`conventions.md`](../conventions.md) §4 with the index
put in, n sin β_m = mλ/(Λ sin γ) − sin α, on the transmitted branch of the
same section, cos β_m < 0. In `ScalarSolver`'s own form,
G_m = ∫ e^{+iΦ_m(t)} e^{−2πimt} dt:

- **order-dependent**: Φ_m(t) = k g(t) sin γ (cos α + n cos β_m). This is
  `ScalarSolver`'s reflective phase with nothing changed but the index and
  the branch. A raised surface (§3 puts the material at y ≤ g) shortens the
  path in vacuum by g cos α and lengthens the path in the glass by g n |cos β_m|.
  With cos β_m negative, both are in the one expression, so reflection and
  transmission share a formula. It is symmetric under swapping the incident
  and diffracted waves, so it is reciprocal, and it puts the blaze where a
  refracting prism facet sends the light at every α, not only at one angle.
- **order-free**: Φ(t) = k g(t) sin γ (cos α + n cos β₀), with β₀ the zero
  order. One transmittance function, so a single FFT, and the sum of
  efficiencies conserves energy (Parseval).

This is the same three-way conflict as in [`scalar.md`](scalar.md) §5, carried
over unchanged: energy conservation, reciprocity and blaze direction cannot
all hold at once. **The proposal is the order-dependent phase**, so that the
scalar solver keeps one invariant, reciprocity, in both directions. The
energy deviation would then be reported, never renormalised away, exactly as
for reflection. The alternative is to offer both. That is a judgement call
and is left open in §7.

At normal incidence the two phases differ only through cos β_m against
cos β₀, and the measurements below cannot tell them apart. At α = ±30° they
can, and in the thin case the order-dependent phase is the one that matches
RCWA's change with angle (§5).

## 3. The flux factor

Proposed: the flat-interface TE Fresnel transmittance,

```
O_m = 4 cos α · n |cos β_m| / (cos α + n |cos β_m|)²
```

with the magnitude taken, because cos β_m < 0 on the transmitted branch
(conventions §6: signed components in the fields, magnitudes in the ratio).

It has the same form as the reflective solver's symmetric obliquity and is
reciprocal for the same reason. In the shallow-groove limit it gives the
zero order the plain Fresnel transmittance. Measured: 0.8683 against RCWA's
0.8678 for a 100 nm lamellar groove at Λ = 10 µm.

Scalar theory ignores polarization, and TE and TM Fresnel differ at
oblique incidence. The candidates are: TE for every polarization, which is
what was measured; the polarization asked for; or the mean for unpolarized.
Using the polarization asked for is the least surprising choice. The
solver's degeneracy note on the provenance would then say that only the
interface factor depends on polarization.

For discrete bars in vacuum at X-ray wavelengths, n ≈ 1 − δ + iβ, so the
interface factor is 1 to within δ. The bars' absorption is what matters, and
it enters through the imaginary part of the phase. A bar is then an amplitude
grating as well as a phase grating, the transmissive counterpart of the
`"local"` reflectivity model.

## 4. Material index: does a table come back?

- **Continuous relief** needs the substrate's real index n. `Transmission`
  already defines a transmitted order only for a lossless substrate, so the
  relief case is real-n by construction. The package takes it through the
  materials layer as it does now. The app can take one typed number, n at the
  wavelength, and ship no table.
- **Discrete bars** need a complex n, so in practice δ and β, which for X-rays
  means CXRO/Henke-type data. The package already has the answer: a user
  table, `typical:` or `factors:`. The app can again take typed values and
  embed nothing. So **no table has to come back into either half**. The
  public-domain-data rule for the app holds without a decision.

## 5. Measurements

Run on 2026-11-20 against `rcwa` (truncation 40 at Λ = 2.5 µm, 90 at 10 µm):
λ = 500 nm, TE, a relief cut into a lossless n = 1.5 table, transmitted into
the glass. "Thin" is the order-free phase and "refr" the order-dependent one,
both with the §3 factor. `python benchmarks/scalar_transmission.py`
reproduces both tables in under a minute.

Normal incidence, efficiency of the orders named:

| grating | Q | order | RCWA | thin | refr |
|---|---|---|---|---|---|
| lamellar, h 100, Λ 2.5 µm | 0.034 | 0 / ±1 | 0.8645 / 0.0377 | 0.8683 / 0.0372 | 0.8683 / 0.0353 |
| lamellar, h 500 (π step), Λ 2.5 µm | 0.17 | ±1 / ±2 | 0.3824 / 0.0142 | 0.3898 / 0 | 0.3891 / 0 |
| lamellar, h 1000 (2π step), Λ 2.5 µm | 0.34 | 0 | **0.6897** | 0.9600 | 0.9600 |
| blazed into 1st, h 1000, Λ 2.5 µm | 0.34 | blaze | **0.7827** | 0.9617 | 0.9594 |
| lamellar, h 100, Λ 10 µm | 0.002 | 0 / ±1 | 0.8678 / 0.0372 | 0.8683 / 0.0372 | 0.8683 / 0.0370 |
| lamellar, h 500, Λ 10 µm | 0.010 | ±1 | 0.3889 | 0.3891 | 0.3891 |
| lamellar, h 1000, Λ 10 µm | 0.021 | 0 | 0.8799 | 0.9600 | 0.9600 |
| blazed into 1st, h 1000, Λ 10 µm | 0.021 | blaze | 0.9181 | 0.9601 | 0.9601 |

Blaze peak at α = ±30°, same blazed gratings:

| Λ | α | RCWA | thin | refr |
|---|---|---|---|---|
| 2.5 µm | −30° | 0.6014 | 0.9050 | 0.8085 |
| 2.5 µm | +30° | 0.6161 | 0.9270 | 0.9365 |
| 10 µm | −30° | 0.8231 | 0.9112 | 0.8886 |
| 10 µm | +30° | 0.8669 | 0.9167 | 0.9344 |
| 10 µm | change, −30° to +30° | +0.044 | +0.006 | +0.046 |

What these say:

- **Shallow and thin, both phases agree with RCWA to about 0.5%.** That is
  where slice 1 can promise agreement.
- **Q is the right axis, and the depth of phase matters too.** At Q = 0.34
  both phases miss the blaze peak by 0.18. At Q = 0.021 they are still 0.04 to
  0.08 over on the 2π-deep gratings, where scalar theory predicts a groove
  that is invisible or perfectly blazed and the real edges scatter. A
  warning threshold therefore wants Q and the phase excursion together, the
  way the reflective solver's energy deviation scales with phase excursion.
- **In the thin case, the oblique rows favour the order-dependent phase.**
  At Λ = 10 µm (Q = 0.021) RCWA's blaze peak rises by 0.044 from −30° to
  +30°. The order-dependent phase gives 0.046, and the order-free phase
  0.006. Both sit a near-constant 0.05 to 0.09 above RCWA, the 2π-depth
  excess of the previous point, so it is the change with angle that tells
  them apart. At Λ = 2.5 µm (Q = 0.34) both are 0.2 to 0.3 above RCWA,
  so their changes with angle carry no weight either way.
- **The signs come from `docs/conventions.md`** (checked 2026-11-20). The angles
  come from `geometry.sin_beta` and `geometry.cos_beta(transmitted=True)`, so
  they are the package's §4. The phase is `ScalarSolver`'s e^{+iΦ} with the
  substrate index put in (§2 above), and it puts the blaze peak on the same
  order as RCWA without being fitted to it. An earlier version of the
  benchmark wrote n sin β_m = sin α + mλ/Λ, the mirrored form that §4 of
  the conventions warns about. It left normal incidence unchanged and
  swapped the scalar columns of the ±30° rows, which had made the
  order-dependent phase look wrong.

## 6. What the API needs

- **Slice 1 (continuous relief).** `ScalarSolver.solve` fills
  `scan.transmission` whenever the problem's substrate is lossless at the
  wavelength, exactly as RCWA does. The meaning of `Problem` is unchanged:
  ridges of `coating` (or `substrate`) on that same material. The reflected
  side for such a problem then wants the substrate's Fresnel reflectivity in
  place of the coating's, which the existing reflectivity models already
  supply.
- **Slice 2 (discrete bars).** `Problem.support`, §9. On the rigorous side
  it was wiring, as expected: RCWA's `Stack` takes a vacuum substrate and the
  membrane as a homogeneous slab below the bars, with no new numerics.
- **Thick.** No scalar code. Warn above a Q threshold, the way
  `_REDUCED_RATIO_WARN` warns, and say in the warning which solver to use.

## 7. Decided, 2026-12-20

1. **The order-dependent phase alone.** No option for the order-free one.
2. **The interface factor follows the polarization asked for**: Fresnel
   TE, TM, or their mean for unpolarized. In a conical mount the groove's
   TE and TM are not the interface's s and p, so there the mean is used
   whatever was asked, and a warning says so. The reflected side still
   averages s and p (`scalar.md` §9), so R + T reaches 1 in the shallow
   limit for unpolarized light, and for TE or TM only at normal incidence.
3. **Warn above Q = 0.17, and separately above a phase depth of π**, each
   warning naming the rcwa solver. Q is taken at the reduced wavelength
   and the coating's real index; the phase depth is the zero order's,
   k h sin γ |cos α + n' cos β'₀|. Both are recorded in the provenance
   notes. At oblique incidence the phase depth of a groove that is a π
   step at normal incidence exceeds π (1.10 π at 30°), so it warns there;
   that region was not measured.
4. **Slice 1 first.** Bars wait for a later decision.

One rule was carried over rather than decided: a wavelength counts as
lossless when the coating's tabulated k is exactly zero, as in RCWA, so the
two solvers record transmission at the same wavelengths. Real glass tables
carry small nonzero k (the bundled `cc0:fused-silica` reads 1e-12 at
300 nm), so they transmit only where the table says exactly 0.

## 8. How it is checked

`tests/test_scalar_transmission.py` holds the first four, with one change
from the plan: the solver cannot send light in from the substrate, so
reciprocity is checked on the interface factor's symmetry under a swap of
the media, and the phase's own symmetry is the reflective one's.

- Shallow limit: zero order to Fresnel T, and R₀ + T₀ → 1 with the substrate's
  Fresnel R on the reflected side.
- Closed forms as tests, as in `scalar.md` §4: a lamellar thin grating gives
  T±1 = (4/π²) sin²(φ/2) times the factor, with φ = k(n − 1)h.
- Reciprocity to machine precision for the order-dependent phase, by the same
  swap test the reflective solver uses.
- Against RCWA over a grid in Q and depth. The table in §5 becomes a test,
  and its agreement gate is the threshold chosen in §7.
- `tools/fixture.json` in the app gains transmitted rows from the same run,
  so the port is held to the package as it is for reflection.

## 9. Slice 2: free-standing bars

Bars of `coating` standing in vacuum, optionally on a flat membrane:
`Problem(support=FreeStanding(membrane=Membrane(material, thickness)))`. The
light transmitted through them leaves into vacuum, so the transmitted orders
are on the reflected orders' axis. The scalar model is
`solvers/_scalar_bars.py`; RCWA solves the same `Problem` exactly, which is
what every number below is held against. `python benchmarks/scalar_bars.py`
reproduces the three tables in about a minute.

### The model

Each column of the groove region holds bar material of thickness `d(t)`
under vacuum for the rest of the depth `h`, and transmits and reflects as a
**coherent slab**, its internal reflections included (the Airy formula; the
module docstring has it). A gap column is vacuum. Every order is a Fourier
coefficient of that one column transmittance, the **order-free** phase, with
the flux factor `|cos β_m| / cos α`. A membrane multiplies each transmitted
order by its own slab transmittance at that order's direction; its reflection,
and multiple reflections between it and the bars, are not modelled.

That is not slice 1's choice of phase, and the reason is a measurement: on
glass bars at ±20° an order-dependent form (the geometric mean of the column
transmittance at the incident and the exit direction) put an order at 0.057
where RCWA has 0.312, while the order-free one gave 0.309.

### Measurements, 2026-12-21

Gold bars, period 200 nm, height 500 nm, duty 0.5 (HETG-like), normal
incidence, TE, transmitted, RCWA at truncation 240 and 360 identical to five
digits, against the scalar model:

| λ | membrane | 0 | ±1 | ±2 | ±3 |
|---|---|---|---|---|---|
| 1.24 nm | none | 0.2580 / 0.2837 | 0.0919 / 0.0900 | 0.0043 / 0 | 0.0119 / 0.0100 |
| 1.24 nm | 1000 nm polyimide | 0.1751 / 0.1925 | 0.0624 / 0.0610 | 0.0029 / 0 | 0.0081 / 0.0068 |
| 2.48 nm | none | 0.2149 / 0.2509 | 0.1033 / 0.1010 | 0.0065 / 0 | 0.0127 / 0.0112 |
| 2.48 nm | 1000 nm polyimide | 0.0420 / 0.0490 | 0.0202 / 0.0197 | 0.0013 / 0 | 0.0025 / 0.0022 |

The same gold bars at 1.24 nm, tilted in plane; the walk-off is
`h tan α` over the 100 nm bar width:

| α | walk-off | 0 | +1 |
|---|---|---|---|
| 0° | 0 | 0.2580 / 0.2837 | 0.0919 / 0.0900 |
| 1° | 0.09 | 0.2476 / 0.2837 | 0.0915 / 0.0899 |
| 2° | 0.17 | 0.2174 / 0.2838 | 0.0896 / 0.0899 |
| 3° | 0.26 | 0.1745 / 0.2839 | 0.0861 / 0.0899 |
| 5° | 0.44 | 0.1054 / 0.2843 | 0.0756 / 0.0897 |
| 10° | 0.88 | 0.0282 / 0.2858 | 0.0509 / 0.0891 |

Glass bars, n = 1.5, 500 nm, period 10 µm, transmitted ±1 and 0, RCWA at
truncation 90: the first orders are within 0.012 everywhere on the grid of
three heights (500, 600, 700 nm), TE and TM, 0° and 20°, and the zero order
is up to 0.085 high (TM, 700 nm, 20°: 0.3568 / 0.4413). At 500 nm the bars
are a Fabry-Perot resonance (`n h / λ` = 1.5), each bar transmits fully, and
the first orders are the closed form `4/π²` times the flux factor, which the
slab model reproduces and a bar with two plain Fresnel faces would not
(0.389 against RCWA's 0.405).

What these say:

- **The first orders are what a thin element gets right**: within 2% for
  gold at normal incidence and 0.012 for glass. The even orders of a
  half-duty grating, zero in scalar theory, are 0.004 to 0.007 in RCWA.
- **The zero order is not**: 10% and 17% high for gold, up to 0.085 for
  glass, at Q of 0.10 and 0.20, where slice 1's Q guard would stay silent.
- **The membrane is a factor**: RCWA's ratio with and without it equals the
  scalar one to four digits, so neglecting the multiple reflections costs
  nothing measurable at X-ray wavelengths.
- **Tilt is a geometric limit, not a Q one.** The bars shadow one another as
  soon as the ray's sideways walk across their height is a fair fraction of
  a bar: the zero order is 30% high at a walk-off of 0.17 (2°) and the first
  order 19% high at 0.44.
- **Opaque bars are amplitude gratings.** 500 nm of gold passes 1.1% of the
  power at 1.24 nm, so the 1.7π phase difference between bar and gap barely
  matters there, and the first orders still agree.

### Decided, 2026-12-21

1. **`Problem.support`**, unset meaning a substrate of the grating's own
   material as before. `FreeStanding(membrane=None)` is vacuum below the
   bars. `substrate` must then be unset and `coating` names the bars. A
   solver that cannot model it refuses it
   (`Capabilities.handles_free_standing`); the integral solver and the
   C-method do, since both are one interface by construction.
2. **The coherent slab per column**, not phase and absorption alone.
3. **Any single-valued profile**, the column thickness being the local
   height.
4. **Every free-standing scalar solve warns that its zero order is the least
   reliable result**, with the numbers above, and names the rcwa solver.

Two guards were set from the measurements rather than asked about, and are
easy to move:

- **Walk-off above 0.17** of the narrowest bar or gap at mid-height warns,
  where the first orders were last within 2%. It is judged on the incident
  direction only.
- **The phase-depth guard of §7 applies only where the bars are lossless**,
  the domain it was measured on; it would otherwise fire on every opaque
  X-ray grating, where the first orders are fine.

Slice 1's Q guard applies unchanged, with `n = 1`. Roughness and
`visibility="horizon"` are refused on free-standing bars, and RCWA refuses
conformal layers on them, since a layer would also coat the bars' undersides
and the gaps.

### Conical mounts and other shapes, 2026-12-22

A second sweep, RCWA at two settings of truncation (and of slices, for the
sloped shapes) that agree to 2e-4 or better on every row but the glass
sawtooth's 1.6e-3.

**Conical mounts**, normal in plane (α = 0), the lamellar bars above:

| γ | gold 1.24 nm, ±1 | gold, 0 | glass 500 nm h 600, ±1 unpolarized | glass, 0 |
|---|---|---|---|---|
| 90° | 0.0919 / 0.0899 | 0.2580 / 0.2837 | 0.3435 / 0.3434 | 0.0701 / 0.0839 |
| 75° | 0.0900 / 0.0879 | 0.2609 / 0.2879 | 0.3300 / 0.3302 | 0.0905 / 0.1115 |
| 60° | 0.0891 / 0.0868 | 0.2594 / 0.2885 | 0.2867 / 0.2873 | 0.1880 / 0.2211 |
| 45° | 0.1015 / 0.0990 | 0.2284 / 0.2567 | 0.2013 / 0.2009 | 0.4235 / 0.4736 |
| 30° | 0.1051 / 0.1020 | 0.2105 / 0.2484 | 0.0686 / 0.0692 | 0.7684 / 0.8193 |

The first orders hold as well off-plane as in plane: within 3% for gold and
0.001 for glass, unpolarized. The zero order runs high by the same 10 to
18%. Gold's TE and TM differ in the fourth digit, so the unpolarized mean
loses nothing at X-ray wavelengths; glass's differ by up to 0.012 from the
mean at γ 45°, which the conical warning is there for. Adding an in-plane
tilt of 1° or 2° behaves as in plane, and the walk-off guard still fires at
2°.

**Other shapes**, normal incidence, TE, height 500 nm (gold) and 600 nm
(glass), all orders −2 to 2 shown only where they matter:

| bars | ±1 | 0 | ±2 |
|---|---|---|---|
| gold sinusoid | 0.0586 / 0.0604 | 0.0469 / 0.0468 | 0.0435 / 0.0449 |
| gold triangle | 0.0489 / 0.0502 | 0.0265 / 0.0265 | 0.0354 / 0.0358 |
| glass sinusoid | 0.3122 / 0.3111 | 0.0786 / 0.0793 | 0.0964 / 0.0962 |
| glass triangle | 0.2648 / 0.2642 | 0.2347 / 0.2352 | 0.0735 / 0.0735 |

| sawtooth (vertical wall) | blaze order | the others |
|---|---|---|
| gold, +1 | 0.1347 / 0.1498 | −1 0.0120 / 0.0063, 0 0.0352 / 0.0265 |
| glass, 1000 nm, −1 | 0.8779 / 0.9204 | each under 0.001 |
| glass, 500 nm, −1 | 0.3569 / 0.3670 | 0 0.3883 / 0.3779 |

What these say:

- **Sloped walls are where a thin element is best**: sinusoids and
  triangles agree in every order, the zero order included, to 3% for gold
  and 0.001 for glass. The zero order's trouble above is a property of
  vertical walls, not of free-standing bars.
- **A vertical wall costs 5 to 11% in the blaze order**, the same kind of
  error the lamellar zero order shows.
- **The first run of this sweep found the sawtooth's blaze in the mirror
  order.** The bars' kernel had the reflective path's sign, which pairs with
  a conjugated phase; with the physical phase of the column it has to be
  `exp(+2πimt)`, because `t` runs along −x (`docs/conventions.md` §3).
  Every symmetric shape hides that, so the lamellar numbers above did not
  move with the fix, and a sawtooth test now holds it.

### Not yet

- the zero-order warning is still raised for every shape, as decided, though
  sloped walls measured no worse than the first orders;
- the app half, which has neither `Problem.support` nor this model.
