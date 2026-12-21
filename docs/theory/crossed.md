# Crossed (2D) gratings: the design

**Status: draft, 2026-12-21. Nothing is implemented.** The roadmap lists
crossed gratings under "later" (`roadmap.md`, regimes table). This page
proposes how the first one gets into the package: which method, what the
geometry and the result look like, what is refused, and how it is checked.
§11 lists the questions that need a decision before code is written. Symbols
and sign conventions are those of [`conventions.md`](../conventions.md), and
the RCWA it builds on is [`rcwa.md`](rcwa.md), whose section numbers are
cited below as rcwa §n.

## 1. What a crossed grating is here

A crossed grating is periodic in two directions in the plane of the surface
and is otherwise the same kind of object as the gratings the package already
solves: a stack of layers between a vacuum superstrate and a substrate, some
of them patterned. Its orders are labelled by a pair `(m, n)`, one integer per
periodic direction, and each order carries one efficiency, the power it takes
away normal to the surface.

In scope for the work this page plans:

- relief and patterned-layer structures periodic on a **rectangular lattice**,
  periods `p_x` and `p_y`: pillars, holes, checkerboards, crossed lamellar
  gratings, a crossed sinusoid by staircase;
- dielectric and absorbing materials from the same tables every solver reads,
  and homogeneous films above and below the patterned region;
- reflected and, into a lossless substrate, transmitted orders, with
  absorption, as rcwa §4 records them.

Out of scope, and refused rather than approximated (§7):

- oblique lattices (hexagonal, or any non-perpendicular pair of periods). The
  formulation takes them with a change to the reciprocal vectors, so they are a
  later slice, not a different method;
- volume gratings, radial and VLS gratings, which the roadmap row also lists
  and which are not periodic in the sense used here;
- crossed gratings by any other method. The integral solver and the C-method
  are 1D by construction (`integral.md` §1, `cmethod.md`), and a scalar 2D
  phase-grating model is easy to write but has no validation story of its own
  until there is a rigorous one to hold it against. It can follow this work.

## 2. Method: RCWA, extended

The Fourier modal method extends to two periodic directions with the least new
machinery of the methods here, and the 1D backend already carries the parts
that are hardest to get right:

- it is fully vectorial and conical (rcwa §2): every harmonic already has both
  `Kx` and `Ky`, and TE and TM are already one coupled `2N` system rather than
  two `N` systems. In 2D `Ky` stops being one number shared by every harmonic
  and becomes a diagonal matrix of its own;
- its S-matrix propagation (rcwa §4) knows nothing about how the harmonics are
  indexed, so it carries over unchanged once the matrices are built;
- its flux-based efficiency and absorption (rcwa §2, §4) are written per
  harmonic and hold for any `(Kx, Ky)`.

What is new is the slab: its permittivity varies in `x` and `y`, so its
Fourier matrices are block-Toeplitz with Toeplitz blocks, indexed by the
harmonic pair `(m, n)`, `m = −M … M`, `n = −L … L`, and `N = (2M + 1)(2L + 1)`.
The curl equations of rcwa §2 keep their form with `Kx` and `Ky` diagonal on
that index:

```
Kx_mn = Kx0 + m λ/p_x,     Ky_mn = Ky0 + n λ/p_y
```

and with `Exx`, `Eyy`, `Ezz` replaced by the 2D Fourier matrices that §4 has to
choose. In 2D there are also off-diagonal products `εxy`, `εyx` that a 1D slab
does not have, and the factorization choice decides whether and how they
appear.

## 3. Geometry and the frame

Internally the RCWA frame of rcwa §2 is kept, `(x, y, z) = (x, z_gl, −y_gl)`,
with `x` the first periodic direction and `y` the second. In the package's own
frame the second period therefore lies along the groove axis `ĝ` of a 1D
grating, which is what makes the reduction tests of §9 a direct comparison:
a crossed cell uniform in `y` *is* a 1D grating with its grooves along `ĝ`.

A **slab** is a background material and a list of shapes, each with its own
material, painted in order so that a later shape covers an earlier one:

| Shape | Fourier coefficients | First slice |
|---|---|---|
| axis-aligned rectangle | closed form, a product of two sincs | yes |
| ellipse, circle | closed form, a Bessel `J1` | second slice |
| polygon | closed form, a sum over edges | second slice |
| raster (a sampled map) | FFT, with the error of the sampling | later, or never |

Closed-form coefficients matter for the same reason the 1D staircase refines
its walls by bisection (rcwa §5): a sampled shape puts a floor under the error
that no truncation gets beneath, and the convergence sweep would then measure
the sampling rather than the method.

A **relief** `h(x, y)` (a crossed sinusoid, a pyramid array) is staircased into
slabs by the mid-height rule of rcwa §5, each slab the region where `h` reaches
its mid-height. Those regions are curved in general, so relief waits for the
second slice's shapes.

## 4. Fourier factorization: the risk that decides the order of work

In 1D, Li's rules (rcwa §3) are what make metallic TM converge, and the tests
hold the backend to them by showing it does *not* converge without them. In 2D
the same question is harder, because at a curved boundary the normal and the
tangent change direction around the shape, and a rule that is right at an
`x`-wall is wrong at a `y`-wall.

There are three known approaches, named here so that the choice is explicit.
**None of their formulas is transcribed in this page**, for the reason the
references give: the founding papers are closed access, and a factorization
written from memory is exactly the kind of error an energy-balance test cannot
see (rcwa §4). Each is to be derived in the implementation's own notes and
tested as §9 describes.

The papers are cited here by author and year only. Their full references are
to be confirmed against the papers themselves, and added to
`references.md`, before slice 1 relies on them.

| Approach | Where it is right | Cost |
|---|---|---|
| Laurent's rule throughout | nowhere it matters: slow convergence at every wall | the baseline, kept privately for the test that shows the others are in effect, as the 1D core keeps it |
| Li's crossed rule (Li 1997), the inverse rule along one direction and Laurent's along the other, per component | exact for shapes whose walls lie along `x` and `y`: rectangles, crossed lamellar, a staircase of rectangles | no extra geometry; the matrices are built from 1D transforms of each row and column |
| a normal-vector field (Schuster et al. 2007; Popov & Nevière's fast Fourier factorization) | curved and slanted walls | needs a smooth field of unit normals over the cell, whose construction is itself an accuracy question |

**The proposal is the second for the first slice, rectangles only**, so that
the first solver is one whose factorization is exact for every shape it
accepts. Curved shapes then arrive in the second slice together with the
normal-vector method, rather than being accepted early with a rule known to be
wrong for them.

## 5. Incidence, polarization and orders

**Incidence needs no new type.** `Illumination.conical(theta, phi)` already
states a polar angle from the normal and an azimuth from `d̂`, which is the
natural pair for a crossed grating, and `Illumination` already resolves every
constructor to direction cosines. So the incident `(Kx0, Ky0)` comes from the
same `Illumination` the 1D solvers read.

**Polarization does need a decision**, because the package defines TE and TM
by the grooves (conventions §7) and a crossed grating has no grooves. Three
options:

1. **s and p, by the plane of incidence**, the convention of most crossed RCWA
   literature and codes. It is defined for every incidence except normal, where
   the plane is undefined and a direction has to be named instead.
2. **TE and TM by the `y` axis**, keeping the 1D definition with `y` standing
   in for the grooves. It reduces exactly to the 1D convention for a cell
   uniform in `y`, and means nothing physical for a cell with no preferred
   axis, such as a square lattice of holes.
3. **A Jones vector**, with s and p as named cases, for a user who needs an
   arbitrary or circular incident state.

The proposal is **1 with 3 underneath**: `Illumination.polarization` keeps its
values for 1D, a crossed solve takes `"s"`, `"p"`, `"unpolarized"` or a Jones
pair, and the reduction test of §9 maps s and p onto TE and TM explicitly where
the two coincide (in-plane, and a cell uniform in `y`). At normal incidence
`phi` names the plane, so s and p stay defined.

**Each order reports its total power** whatever its polarization, as the 1D
backend does (rcwa §2): one efficiency per `(m, n)`. The polarization of the
diffracted orders, which crossed gratings convert freely, is not reported in
the first slice, matching the 1D limitation recorded in rcwa §9.

## 6. What the API needs

Every consumer of a result in the package assumes one integer per order:
`compare`, `convergence`, `checks`, the plots, the GUI's order lists, the CSV
writers. A crossed result put into `EfficiencyScan` with its pairs flattened
would be read by all of them without complaint and mislabelled by most. So the
proposal is **separate types**, which those consumers then refuse rather than
misread:

| Type | Holds |
|---|---|
| `CrossedProblem` | `period_x`, `period_y`, the patterned slabs and films (§3), `substrate` |
| `CrossedScan` | `wavelengths`, `orders` of shape `(K, 2)`, `efficiency` and `propagating` of shape `(W, K)`, `absorption`, `transmission` on its own order axis, `provenance` |
| `rcwa.solve_crossed(problem, illumination, wavelengths, truncation=(M, L), ...)` | the solver, with `workers` and `blas_threads` as every rigorous solver has (`solvers/_execution.py`) |

`CrossedScan.row(n)` returns the 1D slice `n = const` as an `EfficiencyScan`,
so that the existing comparisons and plots can be used on a cut where that is
what is meant, by asking for it.

`truncation` is a pair, because a cell with `p_x ≠ p_y` wants different
harmonic counts in each direction. A single integer means the same in both.
`Capabilities.accuracy_knob` names it, and `check_convergence` sweeps both
together until there is a reason to sweep them apart.

**No GUI in the first slice.** A crossed grating's geometry panel, order
plot (an order map rather than a curve) and cell picture are each real design
work, and they are worth doing once the solver is trusted.

## 7. What is refused

| Request | Response |
|---|---|
| a shape the slice does not support (§3) | `UnsupportedConfiguration`, naming the shape and the slice it arrives in |
| an oblique lattice | `UnsupportedConfiguration` |
| a perfect conductor | not offered, as in 1D (rcwa §1): there is no permittivity to transform |
| a material with gain | `ValueError`, as everywhere |
| a truncation below the highest order the scan reports, in either direction | `ValueError`, naming the order |
| a `CrossedScan` passed to a 1D consumer | `TypeError` from the consumer, which checks the type rather than the shape |

## 8. Cost

Per patterned slab and wavelength the work is one eigenproblem of size `2N`
plus a few `2N`-square products and inverses, as in 1D (rcwa §4), with
`N = (2M + 1)(2L + 1)`. Measured on MC1, one dense complex `eig` at one BLAS
thread (numpy 2.5.4, OpenBLAS), 2026-12-21:

| `M = L` | `N` | `2N` | `eig` | one matrix |
|---|---|---|---|---|
| 3 | 49 | 98 | 0.007 s | 0.1 MiB |
| 5 | 121 | 242 | 0.049 s | 0.9 MiB |
| 7 | 225 | 450 | 0.21 s | 3.1 MiB |
| 10 | 441 | 882 | 1.1 s | 11.9 MiB |
| 15 | 961 | 1922 | 9.4 s | 56.4 MiB |

So a rectangle cell at `M = L = 10`, one slab, 50 wavelengths, is roughly a
minute of `eig` alone before `workers` divides it, and `M = L = 15` is several
minutes per slab. Crossed metallic structures commonly need more harmonics than
that to converge, which is why §4's factorization choice is a cost question as
well as an accuracy one: the right rule is what keeps `M` small.

The in-plane split of rcwa §4 has no counterpart in general, since TE and TM
couple for any `Ky ≠ 0`. Symmetry reductions (a mirror-symmetric cell at
normal incidence) are a known later speed-up and are not planned for the first
slice.

## 9. How it is checked

Nothing here uses the closed-access benchmarks named in
[`references.md`](../references.md). In order of what each pins:

| Check | What it pins | Independent of this code? |
|---|---|---|
| **a cell uniform in `y`** against the 1D backend on the same grating, conical incidence, every `L` | the 2D matrices, indexing and kinematics. With `L > 0` the `n ≠ 0` harmonics are not excited and the efficiencies must agree to rounding | no, but the 1D backend is independently validated (rcwa §8) |
| **a cell uniform in `x`**, the same with the axes exchanged, against the 1D backend rotated by 90° in azimuth | that `x` and `y` are treated alike, which the first check cannot show | as above |
| flat interface and a single film, against Fresnel and Airy at oblique azimuths | the external regions and s/p in the new convention | yes |
| energy balance in lossless cases | signs and normalization only: it holds to rounding at every truncation (rcwa §4) and is not an error estimate | no |
| reciprocity: swapping the incident and a diffracted direction, both reversed | the S-matrix and the flux normalization off any symmetry axis | yes, as a theorem |
| a square lattice of squares at normal incidence: `(1, 0)`, `(0, 1)`, `(−1, 0)` and `(0, −1)` equal, unpolarized | that the factorization treats the two directions alike | yes, as a symmetry |
| convergence in `(M, L)` with Li's crossed rule, and visibly worse with Laurent's throughout, on a metallic checkerboard | that the factorization in §4 is the one actually in effect | the 1D core's own test, extended (rcwa §3) |
| an independent open code, run locally on the same structures | the whole of it | yes |

The last row is the only one that checks the answer rather than its
consistency. **Which code is an open question (§11)**: S4 (Stanford, GPL) is
the best known, and running it on this machine to produce comparison values
would make it a development tool and not a dependency of the package. Its
values would be committed as fixtures with the code, version and inputs that
produced them, as `tools/fixture.json` does for the app.

## 10. Proposed slices

1. **Rectangles on a rectangular lattice.** `CrossedProblem`, `CrossedScan`,
   `rcwa.solve_crossed` with Li's crossed rule, homogeneous films, tabulated
   materials, s/p/unpolarized/Jones. Every check of §9, the independent code
   included if one is settled on. No GUI.
2. **Curved shapes.** Circles, ellipses, polygons with closed-form
   coefficients and the normal-vector factorization, and relief by staircase.
3. **The window**, an order map and a cell picture. Then oblique lattices and
   symmetry reductions as they are needed.

## 11. Open questions

Each needs an answer before slice 1 is written.

1. **Separate types (§6)**, or extend `Problem` and `EfficiencyScan`? The
   proposal is separate.
2. **Polarization (§5)**: s/p with a Jones vector underneath, or TE/TM by the
   `y` axis?
3. **Factorization in slice 1 (§4)**: Li's crossed rule with rectangles only,
   or the normal-vector method from the start with curved shapes in slice 1?
4. **The independent code (§9)**: S4, another open code, or none in slice 1?
5. **Which structure first.** A photonic-crystal slab, a 2D X-ray phase
   grating, an anti-reflection pillar array and a metal hole array stress
   different parts of this. The first validation cases should be the ones
   that will actually be used.
