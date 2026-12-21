---
title: 'gratinglab: an open platform for diffraction grating groove metrology and efficiency analysis'
tags:
  - Python
  - optics
  - diffraction grating
  - diffraction efficiency
  - x-ray spectroscopy
  - atomic force microscopy
authors:
  - name: Jake McCoy
    # orcid: 0000-0000-0000-0000  # TODO(author): add, or delete this line
    affiliation: 1
  - name: Aditi Gangadharan
    # orcid: 0000-0000-0000-0000  # TODO(author): add, or delete this line
    affiliation: 2
affiliations:
  # TODO(author): affiliations are not recorded anywhere in the repository
  # (CITATION.cff carries "FILL IN"); fill both in, with a ROR id if wanted.
  - name: FILL IN
    index: 1
  - name: FILL IN
    index: 2
date: 21 December 2026
bibliography: paper.bib
---

<!--
DRAFT for the authors to review. Every TODO(author) needs a decision before
submission; the cover note in the pull request lists them. Word count of the
body (Summary to Acknowledgements) is about 1,450, inside JOSS's 750-1,750.
-->

# Summary

A diffraction grating is a surface with a regular pattern of grooves that
splits light into its colours. Gratings are at the heart of spectrometers,
from laboratory instruments to the X-ray telescopes that measure the
temperature and composition of hot gas in space. How much light a grating
sends into each colour band, its *diffraction efficiency*, depends on the
exact shape of its grooves, often at the scale of nanometres, and on the
materials they are made of.

`gratinglab` is a Python package that connects the two halves of that
problem. It measures the groove shape of a real grating from an atomic force
microscope (AFM) scan, averaging the grooves of a scan into one profile,
reporting how much the grooves vary, and correcting for the shape of the
microscope tip where that is possible. It then computes the diffraction efficiency of that groove with four
independent methods: the scalar (Kirchhoff) approximation, the integral
method, rigorous coupled-wave analysis (RCWA) and the C-method. Because every
method reads the same description of the grating and the light, their results
can be compared directly, and a difference between them is a difference in
the physics or the numerics, not in how two programs were set up. The package
has a Python interface, a command line and optional desktop windows.

# Statement of need

Efficiency calculations for real gratings face two gaps. The first is between
methods. Rigorous methods for computing grating efficiency are well
established [@maystre2014; @moharam1995; @chandezon1982], but each code
carries its own sign conventions, angle definitions and normalisations, so
comparing two of them on one grating usually means re-entering the problem by
hand and reconciling conventions by trial. When the two disagree it is hard to
tell whether the methods differ or the inputs do. The second gap is between
measurement and model. A model grating has ideal facets, while a fabricated
one has rounded apexes and troughs, varying blaze angles and features an AFM
tip cannot reach. An efficiency computed on the ideal profile cannot tell a
fabrication defect from a modelling error.

`gratinglab` is written for researchers who design, fabricate or calibrate
diffraction gratings, and especially for the soft X-ray regime used in
astronomical spectroscopy [@heilmann2024]. There, gratings are used at
grazing incidence in the extreme off-plane (conical) mount, the integral
method is the established approach [@goray2010], and general-purpose RCWA
codes are least reliable. The package keeps the physical problem, a
serialisable `Problem` and `Illumination`, separate from the numerical
method, so the same object goes to every solver, and it builds that problem
directly from an AFM scan, carrying the measured period and facet angle into
the model instead of a hand-entered approximation.

# State of the field

The standard commercial tool for X-ray and EUV grating efficiency is PCGrate,
an integral-method code [@goray2002]. It is closed-source and runs on
Windows, so its numerics cannot be inspected or extended, and a comparison
against it requires a licence. Open codes exist for the Fourier modal method
(RCWA): S4 [@liu2012] and RETICOLO [@hugonin2021] are widely used, and grcwa
[@jin2020], TORCWA [@kim2023] and nannos [@vial2022] add automatic
differentiation and GPU support for photonic inverse design. These are built
around one method, layered structures and design optimisation at visible and
infrared wavelengths. To our knowledge no open-source package offers the
integral method or the C-method for conical gratings, and none starts from a
measured groove.

We chose to build rather than contribute for two reasons. The comparison the
package exists for needs a problem specification that belongs to no single
method, with conventions that every solver shares and that are written down
once (the package's `docs/conventions.md`); adding an integral-method or
C-method solver to an RCWA package would mean adopting that package's
problem model, which describes layered slabs rather than an arbitrary groove
boundary. And the metrology and the solvers need to share one data model so
that no information, such as the measured period, is lost between them. A
grating's efficiency table computed by another program, such as PCGrate, can
still be read and placed in the same comparison as one of the methods.

# Software design

The organising decision is that the physical problem and the numerical method
are separate objects. A `Problem` (period, groove profile, coating, layers
and roughness) and an `Illumination` (wavelength, direction and polarization)
are immutable, validated `pydantic` models that can be saved and reloaded. A
solver is a plug-in that declares its capabilities and is registered by name
or through a Python entry point, so a backend can live in a separate
distribution and appears automatically in the comparison harness and in the
desktop window. A solver asked for something outside its declared
capabilities, such as the C-method given a vertical facet, refuses with an
error rather than solving a nearby problem, and every result carries a
provenance record of the solver, its settings and the optical constant table
that produced it.

The rigorous solvers were written for this package rather than wrapped. The
integral method follows @maystre2014 for perfect conductors and
@goray2010 for finite conductivity in conical mounts, with a corner-graded
boundary mesh for profiles with corners. The RCWA uses Li's factorisation
rules [@li1996] and a scattering-matrix formulation [@rumpf2011], and the
C-method follows @chandezon1982. Writing them in-house costs speed (the
integral method takes minutes where the scalar solver takes milliseconds),
but it lets all four share one implementation of the grating equation, the
order bookkeeping and the materials layer, so that a disagreement between
methods isolates the methods themselves. The same choice has a cost the
documentation states plainly: an error in the shared conventions would move
every solver together, so agreement between solvers is never treated as
validation. Validation instead rests on closed forms, published benchmark
values [@lalanne2000], energy balance, reciprocity and measurement, and the
repository keeps an inventory sorting each piece of evidence by how
independent of the code it is.

Materials are named, never guessed: a table in the user's library, the
bundled public-domain ultraviolet-to-infrared tables from the
refractiveindex.info database [@polyanskiy2024], X-ray scattering factors
adapted from LLNL's EPICS2025 photon library [@cullen2025epics], a CXRO-format
table [@henke1993], or an explicit approximate model. A wavelength outside a
table raises an error instead of being extrapolated. The core depends only on
NumPy [@harris2020], SciPy [@virtanen2020] and pydantic; the plotting stack
and the Qt windows are optional extras, so a solver-only installation pulls
in no toolkit. The AFM metrology reads Bruker, Asylum Research and Gwyddion
files, fits facets groove by groove, corrects the effective sample size for
correlation between rows of one scan, and applies the morphological tip
erosion of @villarrubia1997 with a map of the regions it cannot recover.

The test suite has about 2,400 test functions and runs on Linux, macOS
and Windows in continuous integration. A mutation-testing sweep of the
physics core killed 763 of 796 mutants, and the surviving ones are recorded
with the reason each survives.

# Research impact statement

<!-- TODO(author): JOSS asks for realised impact, not plans. This section
states only what the repository documents. Add any publication, talk, group
or project that uses gratinglab and that you can name in public, and any use
by people outside the author team. -->

`gratinglab` was developed for the analysis of blazed off-plane reflection
gratings for soft X-ray spectroscopy, the subject of the first author's
earlier work on grating fabrication and testing [@mccoy2018; @mccoy2020apj;
@mccoy2021thesis]. Its first research use was a re-analysis of the December 2018 measurement
campaign published by @mccoy2020apj and corrected by @mccoy2022erratum:
296 absolute per-order efficiencies measured at a synchrotron beamline on a
grating whose groove was also scanned by AFM. The package's metrology,
applied to the surviving scans, independently confirmed the trapezoidal
groove that the paper had fitted to its efficiency data, to about 10 nm on
each land and 6 nm in depth. Its three rigorous solvers, run on that measured
groove, agree with one another to $2\times10^{-4}$ RMS and with the
measurement to 0.038, which places the remaining residual outside the
solvers. The analysis, including a convention error the data exposed and the
hypotheses about the groove it tested and excluded, is recorded in the
repository's `docs/findings.md`.

The package is released on PyPI, with 54 tagged releases since October 2026,
a changelog, a citation file and a Zenodo DOI.

# AI usage disclosure

<!-- TODO(author): JOSS requires (1) the tools and models, with versions,
and where each was used; (2) the nature and scope of the assistance; and
(3) your own confirmation that the human authors reviewed, edited and
validated all AI-assisted output and made the core design decisions. Only
you can state these. The paragraph below is a frame to complete, not a
statement of fact. -->

Generative AI tools were used in developing this software, its
documentation and this paper. [TODO(author): name each tool and model with
its version, and say where it was used: code, tests, documentation, paper.]
[TODO(author): describe the kind of help, for example drafting code to a
specification, writing tests, refactoring, drafting documentation and this
paper.] The repository's validation inventory (`docs/validation.md`) records,
for each part of the package, the evidence that it is correct and how
independent of the code that evidence is, and it was written as part of the
oversight of AI-assisted work. [TODO(author): confirm, in your own words,
that the human authors reviewed, edited and validated all AI-assisted output
and made the core design and architectural decisions.]

# Acknowledgements

<!-- TODO(author): JOSS asks for every source of financial support and
whether the sponsor had any role in the work. Add funding here, or state
that there was none. -->

We thank [TODO(author)].

# References
