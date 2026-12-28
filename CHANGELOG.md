# Changelog

Notable changes, newest first. The project is pre-1.0, so a minor version may
change an interface; any such change is stated here when it is made. The
versioning policy, including what 0.2 and 1.0 will mean, is in
[`docs/roadmap.md`](docs/roadmap.md#versioning).

The format loosely follows [Keep a Changelog](https://keepachangelog.com). The
version is read from `gratinglab.__version__`, and a release commit moves the
entries under "Unreleased" into a section named for the new version;
`tests/test_changelog.py` fails if it does not.

## Unreleased

### Added

- **Free-standing bars in the window.** The Surface group has a Support
  selector, Substrate or Free-standing, and a Membrane field for a film under
  the bars, written as a layer is (`epics:Si3N4 100`). The geometry drawing
  leaves the gaps between free-standing bars open, "Copy as Python" writes
  the support out, and the Integral and C-method tabs refuse it on the
  Support field rather than from the solve.

### Fixed

- **RCWA stopped, or went wrong, when an order ran exactly along a flat
  film**: a membrane, or any other uniform slab, whose index equals the
  order's `sqrt(kx^2 + ky^2)`. In-plane TE raised "Singular matrix", as
  free-standing bars of 200 nm period on a membrane of index 2 did at 400 nm.
  A conical mount returned efficiencies wrong by order one there, and by up
  to 1e-8 a billionth of the wavelength away, with only the conditioning
  warning to say so. Both now match the neighbouring wavelengths to 2e-10.
  Other results change by rounding only. `docs/theory/rcwa.md` §8 has the
  measurements.

## 0.6.3 (2026-12-22)

A patch release: asymmetric free-standing bars, in the scalar solver, blaze
into the order RCWA does rather than its mirror. Symmetric bars and every
other problem solve exactly as in 0.6.2.

### Fixed

- **Asymmetric free-standing bars blazed into the mirror order** in the
  scalar solver: a sawtooth of glass bars put 0.92 into +1 where RCWA puts
  0.88 into −1. The bars' Fourier kernel had the reflective path's sign.
  Symmetric bars, lamellar included, are unchanged.
  `docs/theory/scalar-transmission.md` §9 now also measures conical mounts
  and sloped bars against RCWA.

## 0.6.2 (2026-12-21)

Free-standing bars: a grating's bars can stand in vacuum, optionally on a
membrane, rather than on a substrate of their own material. RCWA solves
them exactly and the scalar solver as a thin element. Existing problems
solve exactly as before.

### Added

- **Free-standing bars**: `Problem.support = FreeStanding(membrane=...)`
  puts the bars of `coating` in vacuum, optionally on a flat `Membrane`,
  instead of on a substrate of their own material: X-ray phase gratings and
  HETG-style bars. RCWA solves it exactly, and the scalar solver as a thin
  element, each column of bar a coherent slab. Its first orders were within
  2% of RCWA on gold bars at 1.24 nm and 0.012 on glass bars at 500 nm; its
  zero order runs high, by up to 17%, and every free-standing scalar solve
  warns so. A tilt that walks the ray across more than 0.17 of a bar warns
  too, since the bars then shadow one another. The integral solver and the
  C-method refuse it. `docs/theory/scalar-transmission.md` §9 has the
  measurements, and `benchmarks/scalar_bars.py` reproduces them.

## 0.6.1 (2026-12-21)

A patch release: the C-method caps its BLAS threads and takes workers, as
the other rigorous solvers do, RCWA does less redundant work, and the
window's solves honor the BLAS cap. Efficiencies change only by rounding.

### Added

- **Four example gratings** in `examples/`: a ruled blazed grating in
  Littrow (06), a holographic sinusoid (07), a lamellar grating with no
  zeroth order at a quarter-wave depth (08) and a gold soft X-ray grating in
  the off-plane Littrow mount (09). Each is also an example in the
  gratinglab app, whose new "copy as Python" writes the same grating, and
  `tests/test_examples.py` runs all four.
- **The C-method takes `workers` and `blas_threads`**, defaults 1 and 1,
  as the RCWA and integral solvers do. It never capped its BLAS pools, and
  nearly all its time is one `eig` per wavelength and polarization, so on a
  busy machine OpenBLAS's thread-per-core default made it 60 to 90 times
  slower: a 41-wavelength blazed scan at truncation 32 took 88 s to 128 s on
  a 4-core machine running the test suite, against 1.4 s capped. The result
  equals an uncapped run up to BLAS rounding (1.6e-14 on that scan), and is
  the same for any `workers`. The window's C-method tab now uses several
  cores.

### Changed

- **RCWA forms fewer dense products** in its layer and star S-matrices:
  four of nine in `_layer_s` and two of ten in `_star` go. A 21-wavelength
  metal blazed scan went from 12.52 s to 12.01 s; efficiencies move by at
  most 1.9e-13.

### Fixed

- **The window's solves ran on every BLAS thread.** The solvers' cap does
  not take when it is set from a thread other than the main one, and the
  window solves on a worker thread, so its RCWA, integral and C-method scans
  ran uncapped, slower on a busy machine and different in the last bits from
  a direct solve. The window now holds the cap from its main thread while it
  is open.

## 0.6.0 (2026-12-20)

A minor release: the scalar solver computes transmitted orders, a new kind
of result for it, and a scalar run into a lossless coating now reports
R + T. Its reflected orders are unchanged.

### Added

- **The scalar solver gives transmitted orders an efficiency** (#83): where
  the coating a relief is cut into is lossless, `scan.transmission` holds
  the orders transmitted into it, as RCWA's does. The phase is the
  reflective one with the substrate index put in, order by order, so the
  result stays reciprocal; the flux factor is the flat-interface Fresnel
  transmittance for the polarization asked for. Two warnings name the rcwa
  solver: a Klein-Cook Q above 0.17, where the groove region is too thick,
  and a phase depth above π, where even a thin grating missed RCWA by 0.04
  or more. `docs/theory/scalar-transmission.md` has the design and the
  measurements.
- **The efficiency plot draws each transmitted order**, dashed, in the
  colour of the reflected order with the same m, wherever a scan has
  transmitted orders: the scalar, RCWA, integral and C-method tabs. One
  checkbox in the order list shows or hides both, its label gives each
  side's peak (`m=+1   R 0.0007  T 0.0158`), and an order only the
  substrate admits gets an entry of its own. The Compare tab is unchanged.

### Changed

- **A scalar run with a lossless coating now reports R + T.** Its energy
  warning counts the transmitted orders, so a glass grating that used to
  report its summed efficiency far below unity no longer does, and its
  polarization warning says that only the transmitted orders depend on
  polarization. The reflected orders are unchanged.

## 0.5.10 (2026-12-19)

A patch release: the coatings window offers the bundled EPICS2025 factors
by name. Nothing a calculation returns has changed.

### Added

- **The coatings window offers the bundled EPICS2025 factors by name**: the
  Materials tab's Kind has a "Bundled X-ray factors (EPICS2025)" entry that
  builds an `epics:` formula. Its list starts with the six formulas that
  have a default density and goes on through the other bundled elements,
  which need a density typed; the panel says so when one is missing.

## 0.5.9 (2026-12-19)

A patch release: X-ray scattering factors from EPICS2025 ship with the
package as `epics:`, scripts hear about new releases, the coatings window
offers the bundled CC0 tables by name, and the Mirror tab calls a
transparent layer transparent. Nothing a calculation returns for an
existing input has changed.

### Added

- **Scripts and notebooks hear about new releases**: the first solve in a
  process prints one line on stderr when an earlier run found a newer
  release on PyPI, with the upgrade command. Each release is announced
  once; later runs stay quiet until PyPI lists another. Nothing waits on
  the network: the answer is read from `~/.gratinglab/update-check.json`,
  and a day-old answer is refreshed from a background thread for the next
  run, so PyPI is asked at most once a day. `GRATINGLAB_NO_UPDATE_CHECK=1`
  turns it off, as does `CI`, and `gratinglab.updates.disable()` for one
  process. The windows keep Help > Check for Updates and never print it.
- **The coatings window offers the bundled tables by name**: the Materials
  tab's Kind has a "Bundled table (CC0)" entry listing the seven `cc0:`
  tables, so `cc0:Au` no longer has to be known to be typed. Its density
  field is off there, since a bundled table cannot be rescaled.

- **Bundled X-ray scattering factors, as `coating="epics:<formula>[@<density>]"`**:
  f1 and f2 for 25 elements (H, B, C, N, O, F, Mg, Al, Si, Ti, Cr, Fe, Co,
  Ni, Cu, Mo, Ru, Rh, Pd, Ag, Ta, W, Ir, Pt, Au), 100 eV to 30 keV, adapted
  from LLNL's EPICS2025 photon library, which is licensed CC BY 4.0 rather
  than public domain; `epics_data/LICENSE.md` carries the credit, the licence
  link and the changes. f2 comes from the library's photoionization cross
  sections and f1 by Kramers-Kronig, because its own anomalous scattering
  factors read 5 to 33% high. A name resolves as a `factors:` one does,
  independent atoms at a density, so it is unreliable near absorption edges;
  `docs/epics-xray.md` says where, and how it compares with Chantler's FFAST.
  `tools/epics_tables.py` rebuilds the files.

### Changed

- **The Mirror tab calls a layer that barely absorbs transparent** instead
  of drawing its 1/e depth: a glass in the visible has k near or at zero,
  so its depth ran to 1e140 nm and flattened every other line on the log
  axis. Past a millimetre the line has a gap, the legend says transparent,
  and the panel says where.
- **`CITATION.cff` gives the Zenodo concept DOI**,
  `10.5281/zenodo.25402823`, which resolves to the latest archived
  version. 0.5.7 is the first release Zenodo archived.

## 0.5.8 (2026-12-18)

A patch release: seven optical-constant tables ship with the package under
the `cc0:` prefix. Nothing a calculation returns for an existing input has
changed.

### Added

- **Seven bundled optical-constant tables, ultraviolet to infrared**, as
  `coating="cc0:Al"`, `cc0:Au`, `cc0:Ag`, `cc0:Pt`, `cc0:MgF2`, `cc0:SiO2`
  and `cc0:fused-silica`: Rakić 1995, Olmon 2012 (evaporated), Yang 2015,
  Tselin 2024, and Franta's MgF2 film, SiO2 film and fused-silica plate, from
  the refractiveindex.info database, which is CC0. Each covers 0.2 to 25 µm
  where its dataset does, as a `wavelength (um), n, k` CSV with a `.json`
  naming the dataset, paper, database commit and range, resampled so that
  normal-incidence reflectance stays within 0.1 point of the source and the
  index within 0.001. `materials.cc0` lists them, loads them and returns
  interpolated `nk(name, wavelength_nm)`. A plain `"Au"` is unchanged: it
  still means your own library, `materials.available()` does not list these,
  and an empty library still refuses. `docs/cc0-materials.md` has the
  sources and where they disagree; `tools/cc0_tables.py` rebuilds them.

## 0.5.7 (2026-12-18)

A patch release for citation. Nothing a calculation returns has changed.

### Changed

- **`CITATION.cff` carries an abstract and the PyPI address**, with
  commented-out places for each author's ORCID and affiliation and for the
  Zenodo DOI once the first archived release has one.

## 0.5.6 (2026-12-12)

A patch release: the macOS bundles get ids under magmacrunch.com. Nothing
a calculation returns has changed.

### Changed

- **The macOS bundles' ids are under magmacrunch.com**:
  `com.magmacrunch.gratinglab.desktop` for the chooser, and `.efficiency`
  and `.metrology` for the single-window bundles. They were
  `org.gratinglab.*`, and gratinglab.com belongs to an unrelated company.
  The suffix keeps them apart from the mobile app's
  `com.magmacrunch.gratinglab`, since the iPad app can run on an Apple
  Silicon Mac. A bundle built before this keeps its old id until it is
  rebuilt with `tools/apps.py bundle`.

## 0.5.5 (2026-12-12)

A patch release: the Help menu can check for a newer release. Nothing a
calculation returns has changed.

### Added

- **Help > Check for Updates**, under About in every window. When picked,
  it asks PyPI for the newest release and says whether this copy is up to
  date. If a newer one exists it shows the pip command that upgrades the
  Python running the window, with a Copy button. It installs nothing, and
  nothing contacts PyPI unless the item is picked (#99).

## 0.5.4 (2026-12-12)

A patch release: the Android app is linked, and the Help menu links both
store pages. Nothing a calculation returns has changed.

### Added

- **The README and the project URLs link the gratinglab Android app** on
  Google Play, beside the iOS app. PyPI lists it in the sidebar as
  "Android app" (#96).
- **The Help menu lists the app's store pages** under About, in every
  window: "gratinglab for iPhone and iPad" and "gratinglab for
  Android", each opening its page in the browser (#97).

## 0.5.3 (2026-12-06)

A documentation release: the project page now links the iOS app. Nothing a
calculation returns has changed.

### Added

- **The README and the project URLs link the gratinglab iOS app**, a
  JavaScript port of the scalar solver for iPhone and iPad, published by
  magmacrunch media, LLC. The README paragraph, at the end of the GUI
  section, says the app has none of the AFM metrology or the rigorous
  solvers and that this package remains the reference for its formulas.
  PyPI lists the link in the sidebar as "iOS app" (#92).

## 0.5.2 (2026-11-23)

A patch release: a docstring fix, new checks and benchmarks, and design
documents. Nothing a calculation returns has changed.

### Added

- **The conical grating equation is checked from first principles.**
  `tests/test_geometry.py::TestGratingEquationFromFloquet` derives it from
  ISSI §2.1 by Floquet, without calling `geometry.sin_beta`, and holds
  `sin_beta`, the propagation test and the diffraction cone to it over 2000
  seeded mounts. Every solver takes its order directions from `sin_beta`, so
  agreement between solvers could not have caught a fault there.
- **The first-order oracle behind the scalar obliquity factor is checked
  against the perfect-conductor integral solver**,
  `tests/test_perturbation.py::TestTheOracleAgainstARigorousSolver`: the
  Dirichlet (TE) result to 1e-5 and the Neumann (TM) result to 2.2e-4 on a
  shallow in-plane sinusoid.
- **`benchmarks/coated_scalar_reflectivity.py`** compares the scalar solver's
  `local`, `average` and `facet` reflectivity models with the C-method and the
  integral solver. `local`, the default, follows the per-order reflectivity
  past the critical angle, but is 45% low on the specular order where a
  groove's local graze straddles it. `docs/findings.md` and
  `docs/theory/scalar.md` §9 record the results.
- **`benchmarks/scalar_transmission.py`**, two candidate scalar transmission
  phases against the RCWA.
- **Design proposals, with nothing implemented**:
  `docs/theory/scalar-transmission.md` (#83) and
  `docs/theory/groove-map.md`, for curved and variable-line-space grooves on
  curved substrates. They ship in the wheel with the other theory pages and
  are not in the Help menu.
- **`docs/validation.md`**, a draft inventory of the evidence behind each part
  of the package, sorted by how independent it is.

### Changed

- Three tests say what they check. `test_materials.py` no longer calls its
  invented gold table published Henke constants. The Goray & Schmidt Table 3
  test asserts 1e-4 instead of 2e-3, and the documents now say the agreement
  is within 7e-5. The C-method's Maystre & Popov Table 4.1 TE test compares
  against the integral solver, solved in the test, and asserts the gap to the
  printed value, instead of pinning its own number.

### Fixed

- **`Illumination.offplane`'s docstring** said `graze` is the graze onto the
  grating surface. It is γ, the angle to the grooves, and equals the surface
  graze only at `azimuth = 0`; in general that graze is
  arcsin(cos α sin γ). The code always used γ; only the description was wrong.

## 0.5.1 (2026-11-17)

### Added

- **Example scripts for using gratinglab from your own code**, in `examples/`:
  an efficiency scan from scratch, the scalar solver against the RCWA, your
  own optical constants and the four ways to name a material, a coating as a
  flat mirror, and a blaze-angle and coating sweep. Each runs on a fresh
  install with no tables, and `examples/README.md` lists what to import for
  what. The test suite runs every one, so they match the version they ship
  with.
- **"Copy as Python" in the File menu** (`Ctrl+Shift+C`). In the efficiency
  window it copies a script that rebuilds the problem on screen and solves it
  as the showing tab would, with that tab's settings: one solver on a solver
  tab, the ticked solvers compared on the Compare tab, the problem alone on
  the others. In the coatings window it copies the Mirror tab's calculation.
  The script is written from what the solver was given, and the tests run
  each one against the window's own result.
- **One import line for a script.** `from gratinglab import Problem, Blazed,
  Illumination, solve, materials, Mirror` now works, with `ConformalLayer`,
  the other profiles, `get_solver`, `available_solvers`, `sweep` and `align`
  beside them. `solve(problem, illumination, wavelengths, method="scalar",
  ...)` is new, a one-call shorthand for `get_solver(method).solve(...)`.
  The solvers and the mirror load on first use, so `import gratinglab` costs
  what it did. Every existing import path still works.
- **A guide to using gratinglab from Python**, `docs/python.md`. Its code
  blocks are run by the test suite.

## 0.5.0 (2026-11-17)

### Added

- **A coatings window, "Design a coating" on the main menu**
  (`gratinglab-coatings`). It holds the Materials and Mirror tabs, with a dock
  of its own for the stack, over a Substrate, and a wavelength range: a
  coating can be worked out with no grating in sight. "Send to efficiency
  window" copies the stack into the efficiency window's Surface group and
  leaves its grating, mount and wavelengths alone.

### Changed

- **The efficiency window no longer has Materials and Mirror tabs.** It keeps
  the stack editor in its dock and the Setup reference page, and gains "Send
  coating to coatings window" (`Ctrl+K`) in its File menu, which takes its
  stack and wavelengths across.
- **The Mirror tab's marked angles are a field of its own**, Mark angles,
  taking angles in degrees with optional labels. It read them from the
  efficiency window's mount, which it no longer shares a window with; that
  window fills the field when it sends a coating over.
- **The material library's actions reach every window.** Adding a table or
  rescanning in the coatings window updates the efficiency window's dropdowns
  and Setup page too.

## 0.4.1 (2026-11-17)

### Added

- **The main menu carries the name in block capitals**, drawn in characters
  at its head. The menu is wider for it, up to 400 px where it was 260.
- **A Materials tab, beside Setup.** Three fields build a coating name (a
  table in your library, scattering factors with a formula, or the typical
  model, each with an optional density), so `factors:SiO2@2.2` need not be
  typed from memory. It plots the index against wavelength with the dock's
  scan shaded, the decrement and absorption on a log axis for an X-ray
  material and n and k otherwise, and says where the numbers came from and
  whether they cover that scan, before a solve refuses them. Two buttons send
  the material to the dock's Surface stack, as the grating material or as a
  new top layer. Your library is listed there, a click previewing a table,
  with the three actions that change it.

- **A theory page for the mirror**, in the Help menu as "Flat Mirror & Coating
  Stacks" (`docs/theory/mirror.md`): the recursion, what the penetration depth
  and the bulk thickness each mean, what a flat stack leaves out of a grating,
  and what has and has not been validated.

### Changed

- **Small fixes to the new tabs.** Every layer's thickness has "nm" beside it,
  not only a placeholder while empty. The Materials panel writes the home
  directory as `~` in a table's source. "Model the top layer as bulk" asks
  before it removes the layers, since the dock has no undo.
- **"Add material", "Rescan library" and "Open library folder" moved from the
  Setup tab to the Materials tab.** Setup is now the reference page alone, and
  it lists the `.nk`, `.csv` and `.nff` files a library can hold.
- **The Mirror tab answers first, and follows what you type.** Its verdict
  (whether the top layer reads as bulk) is one line above the plots, and when
  it does, "Model the top layer as bulk" makes that layer the dock's Grating
  material and removes the layers. There is no Calculate button: the tab
  recomputes a moment after its fields or the dock change, while it is
  showing. A wavelength scan can use the tab's own range instead of the
  dock's. An angle scan marks the graze angles the dock's mount puts light at,
  on the grating plane and on the blaze facet.
- **The dock's Surface group is a coating stack you can see.** Layers are rows,
  outermost at the top as the light meets them, each with a material dropdown,
  a thickness in nm, and buttons to move or remove it; "Add layer" puts one on
  top. The material the grooves are cut into sits at the foot, labelled
  Grating (it was "Coating"), with a colour swatch per material. It replaces
  the Layers text field, where `Au 20, Cr 5` had to be typed innermost first.
  The form, saved geometries and `Problem` are unchanged.

## 0.4.0 (2026-11-16)

### Added

- **An X-ray index from tabulated atomic scattering factors.**
  `coating="factors:SiO2@2.2"`, or `materials.factors("C5H8O2", density=1.19)`,
  sums each atom's f1 + i f2 from a `<Symbol>.nff` file per element in your
  library (CXRO's per-element tables, H to U) and turns it into the decrement
  and absorption at that density. Missing elements are named with where to
  download them. "Add material" in the Setup tab installs an `.nff` too.
- **A CXRO table at another density**: `coating="Au@17.5"` scales the `Au`
  export's decrement and absorption from the density its header states.
- **Your own n and k as a plain table.** `<Name>.nk` or `<Name>.csv` in a
  library is `coating="<Name>"`: two or three columns of wavelength (or photon
  energy), n and optionally k, separated by commas, tabs or spaces, such as an
  ellipsometry export. The header above the data must name the first column's
  unit (`nm`, `um`, `A` or `eV`); a file that does not is refused rather than
  read as nanometres. `materials.from_nk_file(path)` reads one directly, and
  "Add material" takes them.
- **A Mirror tab, and `gratinglab.mirror`, for the coating as a flat mirror.**
  The dock's Coating is the substrate under its Layers, reflected by Parratt's
  recursion with Névot–Croce roughness at each interface, scanned over graze
  angle or wavelength. Beside the reflectivity it plots the 1/e depth in each
  material and the thickness the outermost layer needs before the layers
  beneath it change R by less than a tolerance, and says whether the layer as
  deposited is that thick: whether a grating calculation can take it as bulk.
  A bare substrate reproduces the single-interface Fresnel amplitudes, and a
  stack agrees with a characteristic-matrix calculation to 1e-12.

### Changed

- **The Coating and Layers fields accept any name the resolver does**, so
  `typical:`, `factors:` and `Au@17.5` names can be typed there. Coating is
  now an editable dropdown: it still lists your library, and a typed name is
  checked when the form is read. Until this change the dropdown could not be
  typed in at all, so model names reached a solve only from Python.
- The typical-material model now goes through the same index function as
  tabulated factors. Its numbers are unchanged (relative difference 0.0 over
  0.05 to 40 nm for SiO2).

## 0.3.17 (2026-11-15)

### Changed

- **The geometry window's "Send to efficiency window" sits just under the
  form**, rather than at the foot of the dock, where it was far below the
  last field in a tall window.
- **The groove profile plot's title and axis label fit their pane.** The
  title ran past the right edge at the default window size. It is now two
  lines at 9 pt, the x label is "position along d̂ (nm)", and a measured
  profile is named "From file" as in the form rather than by its class.

## 0.3.16 (2026-11-14)

### Fixed

- **The 3D view's labels no longer crowd at the ray tips.** At grazing
  incidence every order's tip lands within a few pixels of the others, and
  labels set round each tip filled that knot, over the rays and the tip
  markers. Labels whose tips crowd together now stand in a column beside
  the crowd, in the order the tips run, each joined to its tip by a leader
  line, and the column keeps off the rays. No label covers another label's
  tip or a tip marker any more; the layout is `gui/label_layout.py`.

## 0.3.15 (2026-11-14)

### Added

- **The AFM window sends a measured groove to the geometry window** as it
  does to the efficiency window: **Send to geometry window** writes the
  groove to a gratinglab `.json`, so the measured period arrives with the
  shape, and the geometry window draws it without solving. From there,
  **Send to efficiency window** carries the same file on.

### Changed

- **The 0.2 metrology milestone is closed**, by the maintainer's decision
  rather than the graduate students' sign-off it was waiting on; see
  `docs/roadmap.md`, "Versioning".

- **The chooser is a compact toolbox**, 260 px wide rather than 460, since
  it now stays open beside the windows. One sentence naming every window,
  and a button for each; what a window is for, and the command that opens
  it directly, are in its button's tooltip, and the Go menu hint in the
  sentence's.

## 0.3.14 (2026-11-14)

### Changed

- **The chooser stays open as the main menu**, as Gwiddion's toolbox does,
  rather than closing once a window is up. Its cards open a window, or bring
  forward the one already open, since there is still one window of each
  kind. Closing it closes every window it opened; a window that refuses to
  close keeps it open.

## 0.3.13 (2026-11-14)

### Added

- **A geometry window, "Explore a geometry" in the chooser.** The geometry
  form and the Grating Geometry tab on their own, with no solver, as a
  reference to turn a grating over in. **Send to efficiency window**
  (`Ctrl+E`) copies the whole form into the efficiency window, opening it
  if none is open, and does not solve; a form that does not parse is not
  sent. Also `gratinglab-geometry` to open it directly.
  `GeometryPanel.write_form` and `MainWindow.open_geometry` are the two new
  methods behind the send.

## 0.3.12 (2026-11-14)

### Changed

- **The Grating Geometry tab's 3D view is painted rather than plotted.** It
  was a matplotlib `Axes3D`; it is now the gratinglab app's arrangement, an
  orthographic camera of its own over QPainter, drawing the same
  `diagram3d.Scene`. The scene fills the view instead of sitting in a cube of
  panes and ticks; twenty grooves, lit from one side so a blaze facet and its
  anti-blaze face read as two tones; rays and grooves overlap in the right
  order; every propagating order is named, with no label covering another;
  a *Zoom to rim* slider replaces the two-state focus button; and the view
  orbits, pans, rolls and zooms about the cursor, by mouse or keyboard,
  keeping every angle true. Colours follow the theme. `build_scene` draws 20
  periods by default rather than 2, centred on the strike point.
- **Plot toolbars follow a theme switched while the window is open.**
  matplotlib before 3.11 colours a toolbar's icons only when it builds
  them, so after View > Theme they stayed dark on dark, or pale on light,
  until the next launch. Each tab now redraws them with endstation's
  `restyle_toolbar`. Requires `endstation>=0.7.1`.
- **The solver tabs' progress bars are endstation's `DelayedProgressBar`**,
  replacing five copies of the same show/hide/range code and the window's
  150 ms timer. Nothing changes on screen: a quick solve still shows no bar,
  a slow one shows it on its own tab only, indeterminate until the solver
  first reports. Requires `endstation>=0.6.0`.

## 0.3.11 (2026-11-14)

### Changed

- **The Help menu has a submenu per section**: About, then *Measure a scan*
  and *Compute efficiency*, titled and ordered as on the chooser. The
  metrology wiki's eleven pages, until now only in that window's Wiki tab,
  are in Help in every window, the chooser's included, and open in the same
  viewer as the theory pages. A section added later brings its pages with it:
  each section names its own Help pages in `gratinglab.gui.launcher.MODES`.
- The chooser's opening sentence and its hint are built from the list of
  sections rather than written for two, so a third joins them ("…, or …") and
  the hint says the Go menu switches to *another* window, not *the other*.
- **The metrology window runs its analysis on endstation's `JobRunner`**
  instead of a `QThread` of its own. Its worker now gets the 8 MiB stack
  LAPACK needs, which the efficiency window was given after a segfault on
  macOS and this window never had. A run started while another is in flight
  still supersedes it, and the earlier result is still never drawn; the
  runner does that now, not a token in the window.
- **So does the efficiency window**, for a solve, a convergence sweep and a
  comparison alike. Nothing changes on screen: one solve at a time across
  the window, Cancel stops the solver at its next wavelength, a result
  that arrives after Cancel is never drawn, and Solve works again straight
  after Cancel. Requires `endstation>=0.5.1`, whose runner lets go of a
  window's callbacks once a solve is settled, so a closed window is freed.

## 0.3.10 (2026-11-14)

### Changed

- **Help pages are rendered by endstation 0.4.0**, which took gratinglab's
  renderer and reading pane so other applications share them. Equations
  render exactly as before, and every page but one is unchanged. The
  exception is the Groove Metrology page, whose numbered steps are now a
  numbered list rather than run-on paragraphs. gratinglab keeps the
  approximate-method banner, menu labels and links between pages.
  Requires `endstation>=0.4.0`.
- **The metrology window's Wiki tab uses the same reading pane as the Help
  pages**, in place of Qt's built-in markdown view: the reading font, a
  centred column of readable width, and tables with room around them. A
  theme change re-renders the page and keeps your place in it.

## 0.3.9 (2026-11-13)

### Changed

- **The themes, the settings store, the remembered folders and layout, and
  the Help menu's frame now come from endstation 0.3.0**, which took them from
  here so other endstation applications share them. Nothing changes on screen
  and saved settings carry over: the store is still `gratinglab`, the theme
  key is the same, and every theme's colours are identical, checked field by
  field. gratinglab keeps its order and diagram colours, its theory pages and
  its About text. Requires `endstation>=0.3.0`.
- **Exports are written whole or not at all.** The `.ggp`, boundary `.json`
  and `.csv`, metrics sidecar and the solver tabs' CSV are written to a
  temporary file and moved into place when complete
  (`endstation.files.atomic_open`), so a failure part-way leaves the previous
  file instead of a truncated one.

## 0.3.8 (2026-11-13)

### Added

- **A File menu with shortcuts.** In the efficiency window, Ctrl+O (Cmd+O on
  macOS) loads a boundary profile and Ctrl+Return solves the tab on screen,
  or runs the comparison on the Compare tab. In the metrology window, Ctrl+O
  opens an AFM file.
- **The windows remember where you were.** Each file dialog starts in the
  folder last used for that kind of file (scans, boundary profiles, optical
  constant tables, exports), and both windows reopen at the size and
  position they were closed at, the geometry dock included.

### Changed

- **The plot gets the room under it.** On the four solver tabs the
  provenance panel is now one row: the solver and its settings, and a count
  of warnings in the warning colour. Click it to read the full text; the
  choice holds for every tab and between sessions. A solve that fails, or a
  form that needs a field, opens the panel by itself. The plot gains about
  190 px of height at the default window size.
- **The name is written gratinglab**, all lower case, as the package and
  the command already were: in window titles, the chooser's heading, Help ->
  About gratinglab, and the macOS bundle names (`gratinglab.app`,
  `gratinglab Efficiency`, `gratinglab AFM`). Bundle identifiers are
  unchanged, so macOS treats a rebuilt bundle as the same app.
- **Plainer wording on screen.** The chooser, the About box, the tooltips,
  the comparison note and the Setup tab's Materials page say what a control
  does without arguing for it. The chooser now names all four solvers.
- **The README, the Help pages and the metrology wiki describe the package
  as it is.** Accounts of earlier versions, of past drafts of a page and of
  bugs since fixed are gone (this changelog keeps them), along with internal
  milestone names and a caveat the README repeated four times. Every
  measured number stays.

### Fixed

- **"Send to efficiency window" reuses the efficiency window the Go menu
  opens.** It built a window of its own, so sending a profile and then
  switching with Go could leave two efficiency windows open.
- **A solver refusing a problem no longer reads like a crash.** The tab shows
  the solver's own explanation without the Python exception name; an
  unexpected error keeps the name and says where to report it.
- `docs/theory/integral.md` said the default mesh was equal-arc and told the
  reader to pass `corner_grading=4`, which has been the default since 0.2.7.

## 0.3.7 (2026-11-13)

### Added

- **The chooser carries the View and Help menus.** It is where a session
  starts and, after "Main Menu", where it returns, and it was the one place
  from which the theme could not be changed and no page could be read: both
  meant opening a window for the sake of its menu bar and then coming back.
  The theme especially, since one manager serves the whole application and the
  setting is not a property of whichever window happens to be open.

  The chooser is a plain `QWidget` and has no `menuBar()`, so it builds a
  `QMenuBar` and hands it to its layout; `install_help_menu` takes one for
  that reason. It installs the theme manager as the efficiency window does,
  so a chooser built any other way does not show a Theme menu that silently
  does nothing.

- **The About box credits both authors and dates the release.** It named
  neither the people who wrote the package nor when the copy in front of you
  was made, which is the first thing a bug report needs. It now reads
  "Version 0.3.6, released 2026-11-13", followed by Jake McCoy and Aditi
  Gangadharan, in the order `CITATION.cff` and `pyproject.toml` give; a test
  asserts those three copies of the author list agree.

  The date is `gratinglab.__version_date__`, a constant beside `__version__`
  rather than something read from this file at run time, because CHANGELOG.md
  is not in the wheel -- only `docs/` is copied in -- so an installed copy
  would have nothing to read. `tests/test_changelog.py` asserts it matches the
  date on the `## <version>` heading, so a release commit that forgets to move
  it fails where it is cheapest to fix.

- **The Help menu is on every window.** The theory pages were reachable only
  from the efficiency window, because that is where they were written. The AFM
  window, merged in later from a project that had none, offered no route to any
  of them -- including the two it needs most: `docs/conventions.md`, which fixes
  the angle conventions a measured profile is reported in, and
  `docs/theory/metrology.md`, which is about that window's own analysis. The
  user measuring a scan was the one user who could not read either.

  The menu now lives in `gratinglab.gui.qt.help_menu` and each window installs
  it, the same arrangement as the Go menu: neither window knows the other has
  one, and a page added to `gratinglab.gui.docs` appears in both at once.

- **A `gui` marker, and `tools/test_fast.py`.** A full run is about 2750
  tests and, on the macOS CI runner, just under seven minutes; on an older
  laptop it is longer and holds every core at full tilt throughout. The ten
  slowest tests are only about a quarter of that, so there is no hot spot to
  carve out: the cost is thousands of small solves, each asking LAPACK for a
  thread per core when the run already has work enough to fill them.

  The tests that build a real Qt window -- the slowest part, and the part a
  thermally-limited machine feels first -- now carry `pytest.mark.gui`, so
  `pytest -m "not gui"` is one flag rather than a list of `--ignore` paths.
  The marker sits per class where a file's pure half is tested without a
  toolkit (`test_gui_compare_tab.py`, `test_gui_launcher.py`,
  `test_gui_theme.py`), so those keep running in the quick pass.

  `tools/test_fast.py` is that deselection plus the two things a wrapper can
  do and a fixture cannot: the BLAS thread variables, which must be set
  before NumPy is imported, and a lower scheduling priority. It passes its
  remaining arguments to pytest, and `--gui` puts the Qt tests back. Neither
  changes what is asserted, and neither replaces the full suite: CI runs
  everything on four legs, and that is still what a push is judged by.

### Fixed

- **A GUI test that raced the worker thread rather than the clock.**
  `test_a_real_timeout_raises_this_and_not_pytestqts_anonymous_error` built a
  window and raced its first solve against a 1 ms wait, reasoning that 1 ms is
  70x under a ~70 ms solve. That was not the race it was in:
  `SolveWorker.finished` reaches the window as a queued event, so a solve that
  lands while the main thread is busy -- between the constructor returning and
  the wait starting -- leaves its event in the queue, and the 1 ms wait is
  itself the event loop that delivers it. `solved` then fires inside the
  budget however small the budget is. Measured: block the main thread for
  100 ms in that gap and it stops timing out, every time, while 0 ms and 50 ms
  still do. It failed on the Windows leg, where that gap is widest, and passed
  on both Ubuntu legs of the same commit. It now waits on the shared `win`,
  whose solve has landed, and triggers nothing, so nothing can emit `solved`
  and the wait has to time out on any machine at any speed -- which also lets
  it share `win` like the rest of the file instead of building a 99th window.

- **Opening a window for the first time no longer freezes the application.**
  Reported on Windows as "almost made the software non-responsive", and
  reproduced on macOS: `open_window` imported the chosen window's module and
  built the window on the GUI thread, with the chooser up and no events being
  pumped. Measured here, the metrology window blocked the GUI thread for 1.7 s
  warm and **8.8 s** on a machine that had not yet built matplotlib's font
  cache -- which happens once per machine, and so is exactly the first open.
  The efficiency window costs 6.6 s on that same cold cache, so this was never
  only the metrology half. Windows adds a multiplier the numbers do not show,
  because Defender scans each of scipy's and matplotlib's binaries the first
  time it is touched, and it paints "Not Responding" over a window that stops
  pumping events for about five seconds.

  None of that work needs the GUI thread. The chooser now imports both window
  modules on a thread of its own while the user is reading it, which is the
  several seconds the measurement needs. Through the real chooser with a cold
  font cache, the click then costs **0.18 s** instead of 8.80 s. A click
  part-way through the import is no worse than before -- the GUI thread waits
  on Python's own per-module import lock, which is the wait it used to do
  itself -- and `open_window` shows a wait cursor for whatever remains.

  Not addressed: `gratinglab-gui` and `gratinglab-metrology-gui` pay the same
  cost with nothing on screen at all, there being no chooser to import behind.
  That wants a splash screen rather than this.

## 0.3.6 (2026-11-13)

### Changed

- **The licence is declared as an SPDX expression**, `license =
  "BSD-3-Clause"` with `license-files`, in place of the table form and the
  licence classifier, which setuptools deprecates and stops building after
  2027-02-18. The licence itself is unchanged. Building now needs setuptools
  77 or later.

### Fixed

- **Help works in an installed package.** The theory pages and the
  conventions lived only in the repository's `docs/`, so every Help page in a
  `pip install` read "Documentation is not bundled with this installation".
  The build now copies them into the package, and `docs/` stays the one copy.
- **Links on a Help page go somewhere.** A link to another Help page opens
  it in a window beside the first, as the menu does. A link to a source file,
  a test or another doc opens that file on GitHub at the installed version,
  and a web link opens in the browser. They were drawn as links and did
  nothing.

## 0.3.5 (2026-11-13)

### Changed

- **The Help pages and the Setup tab read as pages.** The text sits in a
  centred column about a hundred characters wide, in a font slightly larger
  than the controls, with a little more space between lines; a wide window
  adds margin rather than longer lines. Equations are sized from that font,
  so a symbol in a sentence is the size of the words beside it rather than
  half again as large.

- **`write_ggp` writes a header by default**, `3 0 - Polygonal type` and
  `Period: 1 PSC: 1`, which now start every `.ggp` the GUI, the CLI and
  `write_ggp` write. PCGrate 6.7.1 refused a headerless export from the
  metrology GUI with a file type error, which the guide explains: a file with
  no control strings is legal only through the Border Profile Editor (10.2.3).
  `write_ggp(header=False)` still writes the points alone.

### Fixed

- **Math in a sentence sits on the line.** An equation's image used to rest
  its bottom edge on the baseline, so anything with a descender, and most
  things without, rode a few pixels above the words around it. The image is
  now padded about its own baseline, which is measured from the rendered
  glyphs rather than taken from mathtext's box depth: that depth is the
  layout box, and trusting it left `x = 0` higher than `x`.

- **A `.ggp` written here is byte for byte the form of one PCGrate 6.7.1
  loads**, Aditi's working file (2026-11-12), down to its CRLF line endings,
  because PCGrate's border import is sensitive to small differences. The first and last points are written `0 0` and `1 0`,
  the exact text the guide asks for, rather than `0.000000 0.000000` and
  `1.000000 0.000000`: her file with a header and a final line break was
  refused on 2026-10-27 and loads now, and that is what changed in between.
  The file also ends in a line break again, as all 35 of PCGrate's own
  polygonal files do. Leaving it out, from her 2026-10-27 report, was a
  reading of a test that changed more than one thing at once. Her first
  line, `3 0 - Polygonal type`, is not the one the PCGrate guide documents,
  so `read_ggp` still reports such a file as `short-type-line` with
  `format_valid` False; it is what 6.7.1 loads.

## 0.3.4 (2026-11-12)

### Added

- **`materials.typical()`, and `coating="typical:Au"`: an X-ray index from
  physical facts rather than a table**, 30 eV to 30 keV, for Au, Pt, Ni, C, Si
  and O and compounds of them (`typical:SiO2`, `typical:C@2.0` for a density).
  Each core shell absorbs by Kramers' law normalised by its own sum rule, and
  the Kramers-Kronig relation gives the decrement in closed form, so gold at
  1 nm is not the free-electron value 1.5 times too large. Measured against
  CXRO (not committed), the decrement is within a few percent where the model
  gives no caveat and the absorption within a factor of two;
  `docs/typical-materials.md` has the table. It is never a fallback: a plain
  `"Au"` with no table still refuses. Near an edge, above a heavy atom's 4d or
  4f levels, or below 100 eV, each solver adds a provenance warning, through a
  new `OpticalConstants.caveats()` that a table answers with nothing.

- **`Residuals.evanescent_warning()`, and `n_evanescent` in
  `Residuals.summary()`.** A measured point on an order the model does not
  propagate reads a model value of exactly 0 and is folded into every other
  figure in the summary, so a wrong mount showed up only as a large RMS. The
  June 2017 SCIL campaign's angle file had the opposite sign of α, which put
  59 of its 123 points there, and the first comparison read 0.157 with
  nothing to say why. The warning counts the stranded points per order against
  that order's own points, so a point at the end of the arc, which can be
  real, reads differently from a whole order lost to the sign of α. It is a
  returned message rather than a Python warning, because the edge-of-arc case
  is legitimate: the TASTE campaign has two such points at its published mount.

- **A solve that never signalls in the Qt tests now says why.** The shared
  `win` fixture waited on `window.solved` with a bare `qtbot.waitSignal`, and
  on 2026-10-31 a full-suite run produced one `Signal not emitted after
  10000 ms` with no further information — and attributed it to
  `TestRimFocusAndPresets::test_choosing_it_also_focuses_on_the_rim`, which has
  no timing dependency of any kind. 98 of that file's 157 tests take the
  fixture, so the blamed test was simply whichever one was in setup, and the
  first investigation went to the wrong place.

  The wait now takes `raising=False` and reports the state that explains it:
  whether the worker thread exists, is running or has exited, and how many
  `SolveWorker.finished` and `MainWindow.solved` emissions arrived. Those three
  separate the real candidates — a window that never started a worker, a worker
  that starved or died in the solve (`_start_worker` documents a QThread stack
  size that segfaults the process on a dense complex solve), and a `finished`
  that arrived but was dropped by `_on_solved` because `_tokens` called the
  result stale, which is a genuine code path rather than a malfunction. The
  message also names which wait timed out, since 98 tests share one.

  The timeout itself is unchanged at 10 s, deliberately: it is about 140× the
  ~70 ms this solve takes, so raising it would only make a hang slower to
  report. The earlier claim that the test sat at the edge of a 10 s budget was
  wrong — it conflated a single-test pytest invocation's 11.21 s of wall time
  (process start, imports, Qt init, construction, teardown) with the signal
  wait. A constructor/wait race was also ruled out by experiment: `solved` has
  0 emissions before the wait begins, because nothing spins the event loop
  between `MainWindow()` returning and `waitSignal` starting.

### Changed

- **The integral solver's Kummer tails are built in cache-sized blocks.** A
  profile of one 512-point solve put 1.26 s of 1.7 s in the Horner loop of
  `kernel_geometry`, which allocated a P-square temporary per term and
  streamed it through memory 256 times. It now runs in place, 32 rows at a
  time. `benchmarks/solver_speed.py --env single --repeat 2` on MC1:
  `integral-512` 1.23 s to 0.61 s, `integral-scan-8` 3.93 s to 2.65 s, with
  checksums equal to 4e-16. A scan gains less because it builds the geometry
  once. No result changes; the integral tests pass unchanged.
- **The window solves a scan's wavelengths on several threads.** The integral
  and RCWA solvers have taken `workers` since 0.2.0, but it defaults to 1 and
  the window passed nothing, so every scan in the GUI ran on one core. Solves,
  convergence sweeps and Compare now pass the core count less one, capped at
  8, to any solver whose `solve` accepts it, and keep a `workers` already
  given. A 32-wavelength integral scan on MC1 (16 cores): 5.05 s at 1, 1.69 s
  at 4, 1.34 s at 8, 1.22 s at 12, each identical to the serial result.

### Removed

- **The CXRO gold table, `materials/data/Au.txt`, is gone from the
  repository.** gratinglab now commits only data that is its own or in the
  public domain, and CXRO's site states no data licence. The table never
  shipped in a wheel or sdist, so no install changes; it stays in the git
  history and in GitHub's source archives for 0.1.0 to 0.3.3. A checkout no
  longer resolves `coating="Au"` by itself: add a gold table to
  `~/.gratinglab/materials` or a directory named in `GRATINGLAB_MATERIALS`,
  as an install always needed (`SOURCES.md` says where to get one).

  The test suite runs on `tests/data/materials/Au.txt` instead, an invented
  table with gold-sized power laws and no absorption edges, written by
  `make_au.py` beside it. Without the CXRO file 192 tests failed; on the
  stand-in all but four passed unchanged, and those four were pins of gold's
  own numbers. The C-method's steep-wall reference was re-solved on it (1600
  boundary points, 1200 agreeing to 4e-6); the horizon test now pins the
  fraction shadowing removes, 0.677 on either table, rather than gold's
  efficiencies; the unclosed-polygon bound fell from 5e-3 to 2e-3, still ten
  times the mesh error, because the stand-in misses by 3.7e-3 where gold
  missed by more; and the reader's published-value check now tests the
  generator's formula. Numbers in `docs/findings.md` and `docs/theory/` were
  measured on CXRO gold and are left as that record.

## 0.3.3 (2026-10-31)

### Added

- **The Littrow mount: `geometry.littrow_alpha` and `Illumination.littrow`.**
  `sin α = mλ / (2p sin γ)` puts order m back on the azimuth it arrived on, in
  any mount from in-plane (the default) to extreme off-plane, and that angle is
  also the facet angle that blazes into the order there. An order that cannot
  reach Littrow short of grazing is refused with the condition it fails.
  Ported from PyXFocus's `grating.py` and held to it in `tests/test_littrow.py`,
  which pins the two frames from direction cosines: PyXFocus measures `inc` as
  the graze onto the surface, not γ, so the two share only the dispersion
  cosine (conventions §10, row 8).

- A second measured campaign has been predicted, the first on a replica
  grating: the ALS June 2017 run on the Au-coated inverted SCIL replica. 123
  absolute per-order efficiencies, orders −1 to 4, 1.38 to 4.77 nm, against a
  groove measured by AFM three months before the beam time. The integral
  solver reaches **RMS 0.0480 with nothing fitted** — the scalar solver 0.0902
  on the same groove — where the OGRE laminar attempt reached 0.0706 on a
  *fitted* two-parameter groove. The grating and the scan are tied together by
  the period: six 1 µm scans give 162.7 nm against the beamline's own
  159.9 ± 3.3 nm. The whole residual sits in orders +2 and +3, with the zero
  order the best modelled of the six at 0.0081. It does not yet settle anything
  stated against the measurement's error bars: the reduction wrote energy and
  efficiency only, so the residuals are unweighted; the σ has since been
  recovered from the same reduction and is detector noise alone, 0.082% of each
  point, which puts a 1%-accurate model 12σ from every one of them, so the gate
  still needs a systematic term the campaign never formed.
  `findings.md`, "The June 2017 SCIL campaign", has the per-order table, the
  convergence ladder and the three remaining gaps. Also recorded there: the
  mounting is a free bit that only the data can set, and the mirror is better
  by a factor of 3.3; and `conductivity="tabulated"` cannot be run past 1024
  boundary nodes on this hardware, the 2048 rung passing 8 GB resident and 15
  minutes against 9.5 s one rung below.

- **A `.txl` writer: `io.txl.dumps` and `io.txl.write`.** Raith TEXTLIB /
  LETXTLIB text layouts for a grating, which is the format BEAMER's
  `import_txl` reads and the one `ebl_fracture` already parses. Lengths in are
  nanometres (§1) and the file is `UNIT MICRON`, converted here and nowhere
  else. Two shapes of output, because both appear in the reference files: one
  boundary per groove, which is the only option when the period varies, and a
  compact form of one groove plus an `AREF` that repeats it — 252 bytes against
  90 kB for a 1 mm² grating at 1 µm period, flattening to the same 1000
  polygons and the same 500,000 µm² when read back. A varying period is given
  as a callable of position, and each groove's width is the duty cycle of its
  own *local* period, which is the invariant the 5 mm reference layout holds to
  as its period sweeps 0.954 → 1.050 µm. `docs/roadmap.md` records why a text
  layout is inside this package's line while GPF, fields and dose are outside
  it. A structure name ending in a digit is refused: `ebl_fracture`'s reader
  recovers an `AREF`'s repeat counts as the bare integers on the line, so
  `AREF step1 0,0 1000 1,0 1 0,0` parses with 1000 copies becoming 1, and a
  file written here should not be the one that trips it. `tests/test_txl.py`
  parses the output with a reader of its own rather than that one, 35 tests.

- **The thirteen documented `.ggp` format rules are asserted**, against the 35
  polygonal profiles PCGrate ships (set `GRATINGLAB_PCGRATE_PROFILES_DIR`; the
  tests skip without them) and against `write_ggp`'s own output: two
  space-separated numbers a line, x on [0, 1] and non-decreasing, y on
  [0, 100], first point `0 0`, last point `1 0`, 2 to 5000 data strings.

### Fixed

- **The default data directories, which had gone stale and were silently
  disabling tests.** `~/Documents` was reorganised on 2026-10-30 and the AFM
  scans, the PCGrate reference corpus and the beamline tree all moved under
  `~/Documents/Research/`. The three defaults here —
  `metrology.config.DEFAULT_AFM_DIR`, `tests.corpus.DEFAULT_REF_DIR` and
  `tests.metrology.scans.DEFAULT_SCAN_DIR` — still named the old locations, so
  the scan and corpus tests skipped instead of running. Across
  `tests/test_integral_corpus.py`, `tests/metrology` and
  `tests/test_measured.py` that was 33 skips, of which 32 now run and pass.
  Nothing failed, which is exactly why a full run did not show it: these tests
  are written to skip when their data is absent so that the suite passes on a
  fresh clone, and a moved directory is indistinguishable from a fresh clone.
  The one that still skips wants a `.spm` paired with its Gwyddion `.txt`
  export, and the scans directory holds exports without their sources — a gap
  in that directory's contents, not in its path. `ALS_DATA_ROOT` had the same
  problem; its default lives in `als_eff_meas` and is corrected there.
- **The `.ggp` header this project writes and recognises now matches what
  PCGrate documents.** The *User's Guide of PCGrate-S(X) Series, version 6.1*
  specifies the first control string of a polygonal `.ggp` as
  `3 0 - 20 harmonics - Polygonal type` (10.2.2, p. 63), and all 35 polygonal
  files the program ships carry exactly that line. `write_ggp(header=True)`
  wrote `3 0 - Polygonal type`, which omits the `- 20 harmonics -` segment and
  so fails the documented check, and `read_ggp` compared against that same
  short form -- so every one of the vendor's own files read back as
  `header_variant="commented-canonical"` with `format_valid=False`, despite
  containing no `#` at all. The documented pair is now what is written and what
  counts as `canonical`; the short form is read as `short-type-line` and
  flagged, as are the two hashed variants `np.savetxt(header=...)` produces.
  No number anywhere changes: nothing outside the tests reads either field, and
  the point data always parsed. Headerless output stays the default, which
  10.2.3 confirms is legal input through the Border Profile Editor.
- **`ggp_n_points` is bounded above at 5000** (`MAX_GGP_POINTS`), the most data
  strings 10.2.3 allows. The default of 2000 was always inside it, but a larger
  configured value would have written a file PCGrate refuses to load. The GUI
  spin box, which offered up to 20000, is capped at the same number.

- **`docs/conventions.md` stated the propagating-orders test with the wrong
  sign on `sin α`.** It read `|sin α + mλ/(p sin γ)| ≤ 1`, while the grating
  equation one screen above it, and `geometry.sin_beta`, give
  `|mλ/(p sin γ) − sin α| ≤ 1` — the same expression with the mount mirrored.
  The code was never wrong; the prose was, and it is wrong quietly, because the
  mirrored form still returns a plausible contiguous order range. Taken from
  the documentation, it chose the wrong sign for the α of a measured campaign
  and reported every point propagating, which cost a whole comparison before
  the solver's own `propagating` flags contradicted it.
  `tests/test_geometry.py::TestTheDocumentedPropagationTest` now pins the
  documented inequality to `is_propagating(sin_beta(...))` over a random sweep,
  with a negative control that the old sign disagrees.

- **The `pytest` and `ruff` floors in the `dev` extra now track what CI
  installs.** `pytest>=7` was satisfied by a local 9.1.1 while CI resolved
  9.2.0, and 9.2 stopped accepting `pytest.approx` over a list of tuples: one
  assertion in `tests/test_txl.py` passed here and failed on all four legs.
  The floors are now `pytest>=9.2` and `ruff>=0.17`, the versions CI resolves
  today, because these two are the gate the suite is judged by — an older copy
  does not merely behave differently, it accepts what CI rejects, and ruff
  gains rules between minors the same way. The library floors are untouched and
  stay genuine minimums: CI installing the newest of everything is what caught
  this, and pinning matplotlib or pandas to this week's resolution would throw
  that away while excluding environments the package supports. A new `test.yml`
  step compares each tool's resolved version against its floor and emits a
  `::warning::` once the floor goes stale, so the next such divergence shows up
  in the run that introduces it rather than as a red leg months later.

- **`read_ggp` reads all five of PCGrate's border profile types, not just the
  polygonal one.** It refused 18 of the 53 border profiles the program ships;
  it now reads 53 of 53. Section 10 (p. 59) names the five types and the first
  control string's code selects one: `0 n` trapezoidal (general, lamellar,
  triangular, sawtooth), `1 n` sine trapezoidal (general, sinusoidal), `2 0`
  trigonometric, `3 0` polygonal. Section-dependent carries no code in any file
  here and is refused by code rather than guessed at, with an error that names
  the unknown code and lists the known ones. Every type arrives as `t`/`y`, so
  nothing downstream branches on the type, with the analytic parameters in
  `GgpFile.parameters` and a trigonometric file's Fourier coefficients in
  `GgpFile.harmonics`. The GUI's profile loader and `io.boundary` inherit all
  of it for free.

  The guide documents a *file* layout for two types only — polygonal (10.2.2)
  and trigonometric (10.3.2, p. 66) — so the trapezoidal and sine layouts are
  read off the vendor's own Border Profile Editor exports. Inference is what
  the last `.ggp` correction was about, so the order is not taken on faith: it
  **closes**. The ridge, the land and the two slopes' horizontal extents span
  exactly one period for all nine trapezoidal files, and the same holds for the
  seven sine files with the documented "frequencies F1k and F2k" read as cycles
  per period, making a flank the half cycle of width `1/(2F)`. Sixteen of
  sixteen, and the reader refuses a file that does not close, so a wrong order
  cannot pass unnoticed. The trigonometric convention is checked against
  PCGrate instead of assumed: `Lamellar_converted-to-trigonometric.ggp` is the
  program's own conversion of `Lamellar.ggp`, and its odd sine harmonics are
  `0.5/(nπ)` to one part in 1e9 with `C 0` at 0.125 — the square wave of depth
  0.25 at 50% duty that `Lamellar.ggp` states. The depth reads 8.951% per side
  high, which is the Gibbs overshoot of a series truncated at `n = 100` against
  the Wilbraham–Gibbs 8.9490%, and a property of the vendor's file.

- **A `.ggp`'s period is no longer discarded.** `GgpFile.period` carries the
  number in the second control string. All 53 of the vendor's files have one
  and 19 give something other than 1 (163, 165.755, 160, 161.3, 176.367, 1000,
  11494.3, 2). The module docstring and `docs/conventions.md` both said a
  `.ggp` "carries no period", which was too strong: what it does not carry is
  the **unit**, so 163 is 163 of whatever the task was set in. The sidecar and
  `BoundaryProfile.to_problem` are still the way to get a period in nm, and a
  headerless file — this writer's own default — still carries none at all.
  `GgpFile.psc` carries the profile scaling coefficient and `read_ggp` applies
  it along `y` as 10.3.1 specifies; no shipped file exercises it (21 omit it,
  32 give 1), so that path is documented but unvalidated and a no-op on every
  real file.

## 0.3.2 (2026-10-30)

### Fixed

- **A Nanoscope `.spm` is read the same way up as the Gwyddion export of the
  same scan.** The reader returned the plane as stored, and Gwyddion reverses
  the rows of every Nanoscope import unconditionally
  (`modules/file/nanoscope.c`, `gwy_data_field_invert(dfield, TRUE, FALSE,
  FALSE)`, whose first argument is `yflipped`), so the two input routes were
  mirror images of each other. A flip does not move the blaze angle, which is
  why this survived the reader's introduction; `groove_orientation` does
  notice, and reported −0.3722° of groove rotation for the `.spm` against
  +0.3721° for the `.txt` of one grating. Both now read +0.372°. With the rows
  the right way up the plane and the export agree to 0.00027 nm rms on a scan
  115 nm deep — the text export's five significant digits and nothing else, so
  `test_correlation_is_below_one_because_the_export_was_flattened` has been
  replaced: the shortfall it pinned was the reversal, not the flattening its
  name claimed, and whatever `_flatten` in that filename refers to is not
  visible in the numbers. The two routes' blaze angles now agree to 0.000009°
  with orientation correction off, and to 0.005° with it on, where the floor is
  Gwyddion's `# Height:` line rounding 1.56640625 µm to 1.566 and so shearing
  in a slightly different pixel. The Asylum `.ibw` reader has not been checked
  this way, for want of a file paired with an export.

- **Row-group bands are centred, so a scan measures the same read either way
  up.** The lines that do not divide evenly between the bands used to go to
  the last band, which moved every boundary when the slow axis was reversed —
  and the slow axis *is* reversed between a Nanoscope `.spm` and the Gwyddion
  text export of the same scan, which come out of the two readers row for row
  in opposite order. On an unaltered image this cost 0.002° of blaze angle;
  once `groove_orientation` shears the image, each line moves by an amount set
  by its distance from the centre, and the same reshuffle cost 0.067° between
  the two readings of one TASTE scan — past the 0.05° the two routes are
  pinned to agree within. The leftover lines now come off the centre line and
  the two ends, which leaves the set of bands unchanged under a reversal, and
  `raw_data_multi_group` reports the count as `rows_unbanded`. Swath
  statistics are cut by the same function and are centred with it.
  Row-group numbers on every sample move slightly, since the bands now average
  different lines: the master sample's mean blaze reads 33.13° where it read
  33.23°, and the facet-trim sweep in the Facet fitting wiki page was
  re-measured. Introduced in 0.2.x when groove-orientation correction was
  added, where no real scan was to hand to catch it.

## 0.3.1 (2026-10-29)

### Removed

- **The option to write the `.ggp` header, from the Boundary tab and the
  config.** The "Write the PCGrate header" checkbox, `GGP_WRITE_HEADER` and
  the `ggp_write_header` setting are gone, so the GUI and the CLI always write
  the points alone, which is what PCGrate's border-profile import takes. The
  header was offered because PCGrate was believed to need it, and that was
  never tested; a box that writes files PCGrate rejects is only a way to get
  it wrong. A config that still sets `GGP_WRITE_HEADER` is ignored.
  `write_ggp(header=True)` stays for scripts, and `.ggp` files with a header
  still load.

## 0.3.0 (2026-10-29)

The integral method, RCWA and the C-method are no longer experimental. The
roadmap's criterion was use on a real problem against measurement; the TASTE
campaign below meets it, and the two solver defects it found are dealt with in
this release: the C-method refuses a wall too steep for its truncation (#7),
and `profile_smoothing="auto"` fixes the integral solver's absorption on a
measured polygon (#6), opt-in, with the energy-balance warning naming it. The
scalar solver is an approximation and is described as one. Still open: the
4.6% in `period · sin γ` on the TASTE campaign, and the absorption on a
tightly rounded valley, which is warned about.

### Added

- **The measured comparison the 0.3 gate asks for, with the grating's
  groove.** A second measured comparison, and this one has it: the December
  2018 TASTE campaign published as McCoy, McEntaffer & Miles, *ApJ* **891**,
  114 (2020), erratum *ApJ* **926**, 105 (2022). 296 absolute per-order
  efficiencies from 80 to 800 eV over orders −4 to 8, reduced by
  `als_eff_meas`, against the grating's own AFM scan through
  `metrology.boundary` with tip correction. Every input measured and none
  fitted: RMS 0.0383 in absolute efficiency, 0.0363 with the roughness factor
  the paper applies, against 0.0706 for the OGRE campaign's best two-parameter
  fit. The integral method, the C-method and RCWA agree with one another to
  2e-4 RMS while all three sit 0.038 from the grating, so the residual is
  measured not to be the solver, which is the separation the gate existed to
  make. The solvers waited for 0.3 until the two defects this comparison
  found were dealt with: integral absorption with tabulated metals
  (https://github.com/jamccoy/gratinglab/issues/6) and the C-method on
  near-vertical walls (https://github.com/jamccoy/gratinglab/issues/7), both
  below. See `docs/findings.md`, "The verdict on 0.3, from the TASTE
  campaign".
- `tests/test_measured.py::TestTasteCampaign`, which reduces both halves of
  that campaign and asserts what does not depend on the groove: 296 points
  each with its sigma, round 3a's recovery of the paper's Table 1, round 3b's
  disagreement with it (γ 2.21° against 1.73 ± 0.03 — the order sorter moved
  the beam, as the paper allows for and calls small), and the two measured
  points that the published mount makes evanescent. It needs `als_eff_meas`
  with both TASTE campaigns registered and the private beamline tree, and
  skips without either.
- `tests/test_measured.py::TestTheMeasuredGroovesHandedness`: a `.ggp` and the
  metrology pipeline's `x_norm` run along `+d̂` while `FromProfileData.t` runs
  against it, so they cross through `along_dispersion`. Handing those points
  straight to `FromProfileData(t=...)` solves the groove as its mirror image,
  and the result still looks like a blazed grating — it blazes on the wrong
  side of the arc, where a comparison against measured data reads it as a
  profile error. The convention was already in `docs/conventions.md`; nothing
  held a caller to it. Needs no data and no optical constants, so it always
  runs.
- Two open questions in `docs/roadmap.md`, both found by this comparison and
  neither fixed here (issues #6 and #7, the 0.3 blockers): the integral
  solver's `conductivity="tabulated"` absorption is too large when the
  coating's |n| leaves unity, by 8% of the incident power at 80 eV on gold,
  and it grows with mesh refinement, so it is in the formulation rather than
  the discretisation (the reflected orders are sound to 2e-5); and the
  C-method's guard against a vertical facet is an equality test on the step,
  so a wall at 88.8° passes it and the solver then returns efficiencies up to
  31.
- `Trapezoidal` checked against every solver, across sidewall angle (90 to 30
  deg) and corner radius (0 to the largest that fits) on an OGRE-like gold
  groove in an extreme off-plane mount, with a convergence ladder per solver.
  On sharp corners from 58 to 85 deg the three rigorous solvers converge to
  one answer, the C-method within 2e-4 of the integral solver and RCWA closing
  at about 5.5 times per doubling of truncation. The C-method's practical limit
  there is about 85 deg (6.8e-2 wrong at 89 deg, and its energy balance shows
  it). With rounded corners the C-method is the reference, and the integral
  solver's absorption fails on the fillets (R + A - 1 up to 2), which is the
  polyline fault of issue #6 met on an analytic profile; it warns, and is not
  fixed here. `tests/test_trapezoidal_solvers.py` keeps the cheap cases;
  `docs/findings.md`, "Trapezoidal through the four solvers", has the map.
- From an SEM cross-section to a groove profile:
  `metrology.boundary.trace_cross_section` takes a micrograph from `read_sem`
  and traces the groove boundary along the cleave edge, at the first crossing
  of a level halfway between vacuum and material, sub-pixel down each column
  and across each wall. The first crossing is what keeps a bright edge rim, and
  a bulk darker than it, from being traced twice. It fits the ridge lattice for
  the period and each groove's centre, levels a tilted edge on whole grooves,
  folds every complete groove into one period and returns the averaged groove
  as a `FromProfileData` in the package's conventions, together with a fitted
  `Trapezoidal`: depth, crest and base widths, sidewall angle and corner
  radius, each with a groove-to-groove standard error, and the distance of the
  averaged groove from the fitted shape as the statement of how well a
  trapezoid describes it. The stage tilt's foreshortening is applied only to an
  axis the caller names, and an image that needs it is refused until one is.
  Validated on rendered cross-sections of a known groove at the scale of the
  OGRE micrographs (depth to 0.1 nm, walls to 0.02 nm, angle to 0.05°, errors
  matching the scatter between images); the beam's rounding of the radius and a
  bright rim's outward shift of each wall are measured and documented, not
  corrected. Undercut walls are not traced. See `docs/theory/metrology.md` §6.

### Changed

- **`.ggp` files are written with no header by default.** Aditi reports that
  PCGrate's border-profile import does not want the `3 0 - Polygonal type` /
  `Period: 1 PSC: 1` lines and that she had to delete them by hand. The claim
  that PCGrate needs them was inferred from legacy files, never tested, and is
  corrected in `docs/findings.md`. `write_ggp(header=True)`,
  `GGP_WRITE_HEADER = True` and the Boundary tab's checkbox still write them.
  A headerless file now reads back with `format_valid` true.

### Fixed

- `tests/test_ggp.py::TestRealFiles::test_panter1_profile` expected the
  panter1 apex at t = 0.383, which has been 0.617 since `to_profile` started
  reflecting a `.ggp`'s `+d̂` axis into `t`. The expectation was written at M1,
  before that reflection existed, and was never moved with it; the two numbers
  summing to one is the whole of the difference. The test now also checks the
  reflection's inverse, so the file's own apex is still asserted where the file
  puts it.

- The C-method solved a `Trapezoidal` wrongly. The profile took the FFT path
  meant for smooth profiles, and the FFT of a slope that jumps at four corners
  converges only at first order in the sample count, so the answer sat on a
  floor that raising `truncation` could not move: 3.9e-4 per order on a
  72 deg, 0.425-period gold groove in an extreme off-plane mount, and 1.9e-5
  at 45 deg, while the integral solver agreed with the corrected answer to
  3.5e-7. Nothing warned, because the corner warning read only polygons. A
  sharp trapezoid is now the polygon of its corners, integrated exactly and
  warned about as a corner; a rounded one integrates its straight runs exactly
  and each fillet by Gauss-Legendre in its own angle, converged to rounding.
  A vertical sidewall is still refused, now by the C-method's own message.
- `Trapezoidal.boundary` at `max_corner_radius` carried a phantom corner: the
  crest's zero-width straight run added a second copy of the previous arc's
  end, and the segment between them (about 1e-17 long, pointing anywhere) read
  as a corner, so the graded mesh put two nodes on one point and the integral
  solver refused every `boundary_points`. The zero-width run is skipped now.
- The C-method refuses walls too steep for it instead of returning
  efficiencies that are confidently wrong
  ([#7](https://github.com/jamccoy/gratinglab/issues/7)). Only an exactly
  vertical wall was refused before, so the TASTE groove's 88.8 degree wall
  at 1.55 nm off-plane came back with efficiencies of 11 at truncation 128,
  where the integral solver gives 0.26. The harmonics a wall needs grow
  with its slope times `P sin(gamma) / lambda`; the new
  `solvers.cmethod.wall_floor` reads that from the profile's own Fourier
  series before anything is solved, so it covers every profile type,
  `Trapezoidal`'s fillets included. A floor beyond the 256 harmonics the
  solver accepts raises `UnsupportedConfiguration`, which the C-method and
  Compare tabs name; a truncation below the floor raises `ValueError` with
  the number needed, and the C-method form puts it on the truncation field;
  between the floor and twice it a provenance warning says the energy
  balance can understate the error tenfold there. The floor is set from 140
  truncations across 24 configurations measured against the integral
  solver: below it every answer was off by 3.5e-3 or more, beyond twice it
  by 4e-3 or less (`docs/theory/cmethod.md` section 6). The GUI's default
  scan is unaffected: its 70.5 degree facet needs 29 at 1 nm, under the
  default 32.
- The integral solver's absorption on a measured groove (#6). With
  `conductivity="tabulated"`, a `FromProfileData` profile with no corner, which
  is what an AFM export usually is, returned an absorbed fraction that was
  wrong and did not converge: R + A reached 1.08 on the TASTE grating's
  measured groove at 80 eV, twice the C-method's absorption, while the
  reflected orders agreed with the C-method to 2e-5. The absorption formula was
  right. The cause was the geometry: such a profile is a polygon of thousands
  of points, every one a slight corner of the metal interface, too slight to
  grade towards (under 10 deg) and too many to resolve, and the boundary fields
  came out wrong beside every vertex. The reflected orders pass through a
  smoothing integral and survive that; the absorption is a pointwise product
  and does not, and the error scales with how far |n| is from 1, which is why
  every earlier check, all near |n| = 1, passed. The new `profile_smoothing`
  option meshes such a polygon as a smooth curve, low-passed along its arc by
  a Gaussian: `"auto"` makes it one sixteenth of the shortest transverse
  wavelength in the scan wide, a number sets the width in nm, and `None`, the
  default, meshes the polygon as given, which is how PCGrate joins it. It is
  opt-in because the width is negligible only where it was measured: at
  500 nm `"auto"` moved a finely sampled smooth groove by up to 4e-3 where the
  polygon as given was right. The energy-balance warning now names the option
  for a measured groove, and `provenance.notes["profile"]` records what was
  meshed. On the TASTE-like groove with `"auto"`, R + A - 1
  falls 1.9e-3, 1.3e-4, 7.4e-6 at 256, 512, 1024 points, against 2.5e-2,
  5.3e-2, 2.4e-2 before, and the converged C-method gives the same R to 1e-6
  for the polygon and a smooth fit of it. With the option set, a measured groove with
  real corners (above 10 deg, as a sharp blazed valley is) gets each side
  between them smoothed, the corners kept where they are and graded as before: on a
  sharp-cornered measured trapezoid R + A - 1 falls 9.0e-4, 5.8e-4, 3.6e-4 at
  1024, 1536, 2048 points where the polygon as given stalls near 1.05e-2.
  Analytic profiles, a measured polygon of corners and straight sides, and the
  perfectly conducting condition come out bit for bit as before. See
  `docs/theory/integral.md` section 8, "A measured polygon".

  Known limitation, not fixed: a corner rounded into many slight bends, as
  averaging can round a measured valley, is a curvature the mesh must resolve,
  and smoothing does not help it. On the repository's synthetic tip-dilated
  blazed scan, whose valley turns 104 deg within 5 nm, R is still 7.5e-3 from
  the C-method at 1024 points. The solver warns in provenance when a measured
  groove turns more than 45 deg within 5 nm through vertices each under the
  corner threshold.

## 0.2.8 (2026-10-29)

### Added

- Reading Zeiss SmartSEM electron micrographs: `metrology.io.sem.read_sem`
  returns the image with the instrument's own pixel size attached, together
  with the magnification, accelerating voltage, working distance, detector,
  stage tilt and the foreshortening a tilted stage imposes. The TIFF is
  decoded in-house, as the Nanoscope reader is and for the same reason, so the
  package still depends on nothing beyond numpy/scipy. A cross-section is the
  one groove measurement with no tip to deconvolve, the only one that can see
  an undercut, and the only one that measures the width of a crest, which is
  the feature an AFM tip rounds away. Three traps the format sets are handled
  rather than inherited: the burnt-in data bar is detected and cropped (the
  two instruments draw it differently and one leaves the micrograph showing
  through it), the palette is not mapped because the stored index is already
  the detector level, and the full-precision pixel size in the private tag is
  the *display* pixel, which is twice the image pixel at a store resolution of
  2048 x 1536. See `docs/findings.md`, "What a cross-section shows that a scan
  cannot".
- `profiles.Trapezoidal`: a binary groove with a sidewall angle and a corner
  radius, which is the shape the cross-sections above show an etched grating
  to have -- a trench a third narrower at its floor than at its mouth, with
  crest and floor meeting the sidewall on a radius. It supplies all four
  representations analytically, including the slope across the fillets, and
  reduces to `Lamellar` point for point when the sidewall is vertical and the
  corners are sharp. `Lamellar` is unchanged: it is the idealisation the
  published benchmark tables are computed for, and the validation rests on it
  staying exactly that. Not yet offered in the GUI's profile chooser.
- The measured comparison the roadmap deferred on 2026-10-24 has run, against
  the ALS October 2021 campaign on OGRE laminar grating I: 251 absolute
  per-order efficiencies from `als_eff_meas`, orders −2 to 7, 1.03 to
  2.82 nm. It does not clear the 0.3 gate. The campaign records no groove, so
  the comparison is a fit over depth and duty cycle, and the best leaves an
  RMS of 0.0706 that no recorded uncertainty explains; a fit cannot tell a
  profile error from a solver error, so the solvers stay experimental until
  that grating's groove is measured. `findings.md`, "The measured comparison
  ran", has the residuals per order and wavelength. Two open questions close
  with it: `als_eff_meas`'s recovered alpha is already in
  `Illumination.alpha_deg`'s convention, pinned by a new test in
  `tests/test_measured.py`, and the unrecorded polarization does not matter
  at this graze (TE and TM within 9.1e-4). The numbers were taken before
  `corner_grading` became 4 by default, with the integral solver converged
  at that time's equal-arc mesh. The measurement is not in this repository.

### Fixed

- The Integral tab's refusal of too few boundary points named a count it
  would then refuse, on a graded mesh (the default since 0.2.7): on the soft
  X-ray Au scan, 32 points said "needs at least 208" and 208 said 209. The
  floor there depends on the count, because the coarsest spacing moves with
  it, and it was computed at the count typed. The refusal now names the
  smallest count that clears its own floor, which the form accepts and one
  fewer it does not.

## 0.2.7 (2026-10-28)

### Added

- A Compare tab in the efficiency window. Tick any of the solvers and it
  solves the shared geometry with each, using the settings on that solver's
  own tab, then draws them on one plot (order by the theme's order colour,
  solver by line style) above a second panel of each solver's difference
  from a chosen reference, with a log |Δ| option so a 1e-7 agreement
  between rigorous methods is visible beside the scalar one's. A solver
  that refuses the problem, such as the C-method on a lamellar sidewall, or
  whose own tab rejects its settings, is named in the panel with its reason
  and the others still run. The panel ends every comparison by saying that
  agreement between solvers is not verification: all four methods are
  experimental. Each solver's own provenance warnings are listed under its
  line, word for word, so a verdict such as "EXCEEDS UNITY" arrives with
  the solver's reason and fix. One progress bar covers the whole run, and
  Cancel stops it. Built on `compare.sweep` and `compare.align`; the
  drawing and the panel text are in `gui/comparison.py`, without Qt.

### Changed

- The integral solver grades its mesh towards the profile's corners by
  default: `corner_grading` is 4, in the solver and on the Integral tab,
  where it was 0 (equal arc length). On the GUI's own default blaze (Au,
  off-plane at 1.5° graze, 3.5 nm, 400 points) the equal-arc mesh gave a
  summed efficiency plus absorption of 2.95 and order +2 at 0.4948; the
  graded mesh closes to unity and gives 0.5854, the C-method's value to
  2e-4. A profile with no corner is unaffected, bit for bit. Pass
  `corner_grading=0` to reproduce an earlier equal-arc result. The
  condition estimate the solver records grows on the graded mesh (1.1e7 to
  1.8e7 in `test_conditioning.py`'s 200-point solve, where the equal-arc one
  stayed under 1e6), which is the documented growth, seven decades under
  the warning, and costs no accuracy.

## 0.2.6 (2026-10-28)

### Added

- The AFM boundary pipeline measures the groove residual: the RMS of each
  averaged groove about the average, after registering it by a sub-pixel
  shift and a height offset, per groove and overall
  (`metrology.boundary.groove_residuals`,
  `BoundaryProfile.groove_residual_rms_nm`). It is in the metrics, the
  metrics sidecar, the boundary `.json` and the Boundary tab. Without the
  registration the half-pixel misalignment of the grooves reads 2.1 nm on a
  noiseless synthetic scan; with it, 0.22 nm, and surface noise of known RMS
  reads back at 0.93 of it. It is **not** passed as `Problem.roughness`:
  `to_problem` still defaults to 0.0, and a caller who wants it passes
  `roughness=profile.groove_residual_rms_nm`. The reasons, chiefly that the
  profile is the mean of the scan lines and that its band is not the
  Névot–Croce sigma's, are in `docs/theory/metrology.md` section 4. The
  exported profile is unchanged.
- `tests/test_four_way.py`: all four solvers on one problem through
  `compare.sweep`, a shallow gold sinusoid at alpha = 80 deg over 2 to 6 nm.
  RCWA and the C-method are held to the integral solver order by order, with
  tolerances set from a convergence ladder recorded in the file, and each
  rigorous method to `R + A = 1`. Scalar theory is held only to the right
  orders and a factor-of-two band. Perfect-conductor variants in TE and TM
  need no table and leave RCWA out, which refuses that case.

## 0.2.5 (2026-10-28)

### Changed

- The AFM window remembers its controls column width, and the Import,
  Analysis and Boundary tabs share it: dragging the column in one tab moves
  it in the others, and the window reopens at it. Stored with the theme
  choice (`theming.settings`, now public), so `GRATINGLAB_SETTINGS` redirects
  both. A tab never goes below the width its own controls need.

## 0.2.4 (2026-10-28)

### Fixed

- The README, which is also the PyPI page, still called RCWA and the
  C-method "planned". Both shipped in 0.2.0, with GUI tabs in 0.2.1; its
  Status and Scope sections and the method table now say so, with what
  each has and has not been checked against. No code changes.

## 0.2.3 (2026-10-28)

### Changed

- The AFM window's controls column is a splitter, not a fixed 272 px strip:
  it starts wide enough for its controls, drags wider or narrower down to a
  floor at which labels still fit, and gives the plot the rest. The same
  layout serves the Import, Analysis and Boundary tabs
  (`metrology.gui.qt.layout.controls_beside`).
- One title style for every AFM plot (`gui.theme.set_titles`): what the
  panel is, left-aligned and semibold, and the figures it reports (scan
  width, groove count, method, depth) on the right in the theme's muted
  colour. Titles no longer run to a second line or carry explanations.

## 0.2.2 (2026-10-28)

### Changed

- Requires endstation 0.2.6, and uses its copies of components this package
  had carried its own versions of. Nothing a user sees changes beyond the
  wording of one message:
  - The missing-PySide6 check in `gratinglab-gui`, `gratinglab-app` and
    `gratinglab.metrology.gui.require_qt` is endstation's `require_extra`,
    and its message is endstation's (`pip install -e '.[gui]'`, quoted for
    zsh). `QT_API` is set by importing `endstation.qt`. The console scripts
    still exit with the message rather than a traceback.
  - `metrology.config` finds the project root with
    `endstation.paths.find_project_root` (still `pyproject.toml` only) and
    reads `GRATINGLAB_AFM_DIR` with `data_root`, which also expands `~` in
    it. Both stay strings. The suite's corpus and scan helpers skip through
    `endstation.testing`.
  - The metrology wiki's page list, order and titles come from
    `endstation.docs.index.load_pages`. `WikiPage` and `is_empty` are
    unchanged.
  - `SolveCancelled` is now a subclass of `endstation.progress.Cancelled`.
    It keeps its name and module, so `except SolveCancelled` and
    `raise SolveCancelled` work as before; `except Cancelled` now catches it
    too. The efficiency window's progress callback is endstation's
    `cancelling(throttled(...))`, still throttled to whole percent with the
    cancel checked on every call, and it raises `Cancelled`.
  - Both windows tell a stale result from a current one with
    `endstation.qt.tokens.StaleGuard`.
  - The guard that keeps Python's cycle collector on the GUI thread is
    `endstation.qt.gc_guard`, which this package's copy moved into;
    `gratinglab.gui.qt.gc_guard` is removed.
  - `gratinglab.gui.state.FormErrors` is `endstation.forms.FormErrors`. This
    is the one interface change here: it is no longer a `ValueError` (nothing
    in this package caught it as one), and its `str()` puts each field error
    on its own line instead of joining them with `"; "`. `.errors` is
    unchanged.

## 0.2.1 (2026-10-28)

### Added

- A "C-method (Chandezon)" tab in the GUI: `truncation` (1 to 256, default
  32), the same `conductivity` selector as the integral tab, progress and a
  working Cancel, and the convergence sweep. The solver's warnings (corners,
  condition number, energy balance) print in the provenance panel. A too-small
  truncation is refused on its field before a solve starts, by
  `cmethod.truncation_floor`, the function the solver itself now applies.
  Solvers may declare `Capabilities.accuracy_ceiling`, and the default
  convergence ladder stops there: the C-method's ran on to 2048, so a sweep
  that had not settled by 256 failed on a refused rung instead of reporting.
- An RCWA tab in the efficiency window, the third solver tab, on the same
  skeleton as the integral one. It has the truncation (the knob the
  Check convergence button sweeps) and the staircase's slices (blank follows
  the truncation), and a note that says, once the geometry is known, whether
  the profile is one exact lamellar slab or a staircase, with the TM caveat
  for the latter. Its form refuses what the solver would: no coating, a scan
  outside the material's table, gain, and a truncation that cannot hold every
  reflected or transmitted order, the last through the solver's own
  `required_truncation`, now public, so the two cannot disagree.
- Coated gratings in the window: a Layers field in the geometry panel's
  Surface group, written `Au 20, Cr 5` (material and thickness in nm,
  innermost first), fills `Problem.layers`. Every bad entry is named in one
  error on the field, and a material must be installed, as the coating must.
  A tab whose solver cannot model layers (Scalar, Integral, C-method)
  refuses on the field before anything reaches the worker, rather than
  solving the bare grating; the RCWA tab solves them.

## 0.2.0 (2026-10-27)

A minor release, for two reasons the versioning policy names: the in-house
RCWA backend arrives, with the C-method beside it, and `absorption` changes
meaning (see Changed). The metrology milestone that 0.2 was planned around
has not been signed off yet; see `docs/roadmap.md`.

### Added

- A C-method (Chandezon) solver, registered as `cmethod`, with the integral
  solver's two boundary conditions: `conductivity="perfect"` in any mount and
  `"tabulated"`, one interface into a material read from the coating, coupled
  `E_z`/`H_z` off-plane, absolute efficiencies. Into a lossless material the
  transmitted orders are recorded as the scan's `transmission`, with
  `absorption` keeping the remainder. The knob is `truncation`. It reproduces
  Goray & Schmidt's Table 3, which is Li's C-method, to 1.4e-5 on all twelve
  orders, Fresnel exactly on a flat boundary, and the integral solver to that
  solver's own error on sinusoids in-plane, at 60° and off-plane at 1.5° on
  CXRO gold. Vertical facets, sidewalls and undercuts are refused. Two weak
  regions are measured and reported in provenance rather than hidden: on a
  sawtooth it converges at about first order and its energy balance closes
  long before its efficiencies do, and on a profile deeper than about half
  the period a high truncation exhausts double precision and makes the answer
  worse. The method note is `docs/theory/cmethod.md`; no GUI tab yet.
- Coated gratings: `Problem.layers`, a tuple of `ConformalLayer(material,
  thickness)`, innermost first, each following the surface beneath it as its
  true offset, so convex corners are rounded and concave ones sharp
  (conventions §3). The RCWA models them; every other solver refuses them,
  through a new `Capabilities.handles_layers`, rather than solving the bare
  grating. Checked: a vacuum layer reproduces the bare grating to 1e-12; a
  layer of the grating's own material matches the integral solver on the
  hand-written offset groove to 2e-5 (dielectric) and 2e-4 (metal, TE); a film
  on a vanishing groove is the Airy film. Metal in TM converges, slowly, as
  staircases do on rounded metal corners.

- Transmitted orders. `EfficiencyScan.transmission` is a new optional
  `Transmission` record (its own orders, efficiency and propagating flags,
  under the same zero-means-evanescent rules), filled by the RCWA and by the
  integral solver's tabulated mode whenever the material is lossless. A
  substrate admits more orders than the vacuum, so it has its own order axis.
  `check_energy_balance` adds its total, and the window's plot and provenance
  show `T` and `Σ + T + A`.
- A published conical benchmark for RCWA: Goray & Schmidt's lamellar Tables
  12.1 and 12.2 (ch. 12 of Popov (ed.), *Gratings*, 2014), with the chapter's
  own definitions of the conical angles and of the polarization angles `delta`
  and `psi` mapped onto `solve_stack`, which takes the elliptically polarized
  incident field directly. The dielectric table is matched in all eight
  orders, reflected and transmitted, to half a unit of its last printed digit
  at M = 80, and the opposite handedness misses every order by more than a
  hundred such units. The metallic table is matched only to 1.1e-3 (`R0`),
  and the integral solver, fed the same state, converges to RCWA's answer and
  away from the table (within 6e-5 of RCWA at 1200 points, within 2.2e-4 of
  the table at the paper's 400); recorded in `docs/theory/rcwa.md` section 9.
- RCWA against published lamellar benchmarks (`tests/test_rcwa_benchmarks.py`),
  each value read in a free primary text and cited with its page: Granet's
  metallic TM `R0 = 0.8484781` (as printed by Lalanne & Hugonin 2000 and in
  Popov's *Gratings*, 2014) to 6.3e-4 at M = 80, run through
  `check_convergence` so the one-call converged path is exercised on it;
  Lalanne & Hugonin's dielectric TM `T-1 = 51.062%` to 5.4e-5 at M = 60; and
  Gralak's silicon rods, p, `R0 = 0.9487` to 6.6e-5 at M = 80. Tolerances come
  from truncation sweeps recorded in the tests. Moharam et al. 1995, Lalanne &
  Morris 1996, Li 1996 and Granet & Guizal 1996 are closed access and no value
  from them is used. Two published values are not reproduced and are recorded
  in `docs/theory/rcwa.md` section 9: Granet's TE `R0`, which this code's
  Littrow order matches instead (and the integral solver agrees with RCWA),
  and Gralak's s `R0`, 0.0100 off.
- Condition estimates for the rigorous solvers' dense systems. Every solve
  and inverse in RCWA's core and the integral method's Nystrom systems goes
  through `solvers/_conditioning.py`, which takes LAPACK's `gecon` 1-norm
  estimate from the same LU factorisation for `O(n^2)` extra; the solutions
  are numpy's to rounding. The worst value per group lands in
  `Provenance.notes["condition"]` (`modes` and `smatrix` for RCWA, `nystrom`
  for the integral method), and each solver warns past its own threshold,
  placed by measurement above everything it reaches on ordinary problems:
  `1e10` for RCWA (ordinary at most 4.4e7) and `1e14` for the integral method
  (ordinary up to 4.5e12 on a corner-graded mesh at 3200 points). Measured at
  a Rayleigh anomaly, both stay accurate far past those values, so the warning
  says a problem is unusual, not that its answer is wrong.
- A Rayleigh-anomaly sweep for both rigorous solvers
  (`tests/test_rayleigh_anomaly.py`): RCWA and the integral method under both
  boundary conditions, approaching an order passing off to 1e-8 nm from each
  side and landing on it. Every efficiency stays finite, energy balance holds
  at the solver's usual accuracy, and the gap either side is a square-root
  branch point, `C sqrt(d / lambda*)` with `C` constant to 4% over six
  decades of `d`, which is what tells continuity from a step.
- The rigorous solvers, `integral` and `rcwa`, cap BLAS at one thread for
  the length of a solve and restore the process's setting on the way out,
  however the solve ends. OpenBLAS's thread-per-core default is slower at
  these matrix sizes, and on a busy machine much slower: RCWA paid 20 to 135x
  and the integral solver 1.1 to 3.7x. `blas_threads=None` opts out. The cap
  is process-wide, as a BLAS pool is, and reference-counted so overlapping
  solves on different threads share it. New dependency: `threadpoolctl`
  (pure Python, BSD-3), the maintained way to reach NumPy's and SciPy's
  separate OpenBLAS copies.
- `workers=N` on both rigorous solvers solves wavelengths on `N` threads.
  The default, 1, is the serial loop. The scan is identical to the serial
  one, and the progress contract holds: every call on the caller's thread,
  `(0, n)` first, `done` stepping by one, and `SolveCancelled` re-raised
  unchanged once the rows already running finish, with nothing left running.
  The integral solver gives each thread its own kernel memo over the scan's
  shared geometry (`OperatorAssembler.fork`).
- RCWA solves an in-plane mount as two decoupled `N`-square systems, TE and
  TM, instead of one coupled `2N` system, and skips a polarization nothing
  excites. The backend also forms the flux at the top plane only, which is
  all `absorption` needs; `solve_stack(planes="all")`, still the core's
  default, gives every plane. Both agree with the paths they skip to 1e-12
  (`tests/test_solver_execution.py`).
- `benchmarks/solver_speed.py` times each case in a fresh interpreter under
  inherited and single-thread BLAS. Before and after, on MC1 (16 cores) with
  another session's solver running alongside, best of 3, one wavelength
  unless noted:

  | case | before, default BLAS | before, 1 thread | after |
  |---|---|---|---|
  | integral, 512 points | 2.94 s | 1.43 s | 1.07 s |
  | integral, 1024 points | 10.93 s | 7.80 s | 9.63 s |
  | integral, tabulated conical, 512 | 3.12 s | 2.66 s | 2.65 s |
  | rcwa lamellar in-plane, M=30 | 4.93 s | 0.057 s | 0.024 s |
  | rcwa lamellar in-plane, M=80 | 15.01 s | 0.733 s | 0.232 s |
  | rcwa lamellar conical, M=30 | 3.16 s | 0.046 s | 0.059 s |
  | rcwa lamellar conical, M=80 | 14.18 s | 0.761 s | 0.947 s |
  | rcwa sinusoid in-plane, M=30, 16 slabs | 64.00 s | 0.470 s | 0.322 s |
  | integral, 8 wavelengths, 512 | 13.10 s | 3.55 s | 5.49 s; 1.87 s at `workers=8` |
  | rcwa conical sinusoid, 8 wavelengths | 324.3 s | 4.99 s | 5.18 s; 0.66 s at `workers=8` |

  "After" is with the inherited environment, so it is what a caller now
  gets without setting anything. The conical and integral rows run the same
  arithmetic as the single-thread column before and differ from it by the
  machine's load, which moved between runs (12% to 25% at the start of each,
  and higher while they ran); read differences under about 30% there as
  noise. The in-plane RCWA gain over the single-thread column, 2 to 3x, is
  the decoupling.

- An RCWA backend, `rcwa`, written in-house: the first working slice of
  roadmap item 2. It is the Fourier modal method with Li's factorization
  rules (the inverse rule for the field component normal to the ridge walls),
  Rumpf's symmetric S-matrix rather than a transmittance matrix, and the full
  vectorial conical formulation, so off-plane incidence and TE-TM conversion
  are exact. `truncation` is the accuracy knob. A lamellar groove is one exact
  slab; any other single-valued profile is a staircase whose `slices` follow
  the truncation by default, and an undercut is refused. A `Problem` means
  what it means to the integral solver's tabulated mode, so efficiencies are
  absolute and `absorption` is the power that enters the structure. The core
  solves a layer stack with films above and below the grating region;
  `Problem` cannot describe one yet, so that is tested at the core only.
  Validated without the corpus: Fresnel on a flat interface to 1e-13, the
  Airy formula for a film to 1e-12, reciprocity falling with truncation, Li's
  rule converging on metallic TM where Laurent's is off by a fifth, and the
  integral solver agreeing order by order (to 5e-7 on a dielectric and 8e-4 in
  metallic TM, the gap shrinking as both refine). It registers, so it appears
  in the conformance suite and the Help menu; it has no GUI tab yet. The
  design note and what is not yet validated are in `docs/theory/rcwa.md`.

### Changed

- `absorption` on a scan is now power absorbed, not power that entered the
  material. For the integral solver's tabulated mode on a lossless material it
  used to equal the transmitted power; that is now `transmission`, and the
  absorption is the small remainder, which is the discretisation error. The
  conserved sum, and so `check_energy_balance`, is unchanged in value. On an
  absorbing material nothing changes.
- Solver tabs carry a short label ("Integral" rather than "Integral
  (boundary integral equation)"), with the full name as the tab's tooltip and
  still in the Help menu. The full names overflowed the tab bar.
- The AFM window names the loaded file once, in its window title, instead of
  in the title of every plot on every tab.
- The Boundary tab's ±1σ band is drawn with edges, and more strongly on a
  dark theme, where it had been all but invisible.

### Fixed

- The theme choice is now in every window. The AFM window had no menu bar
  and so no View > Theme at all, and its plots ignored the theme: in Dark the
  controls went dark and every figure stayed white. Both windows now carry the
  same Theme menu (`theming.ThemeMenu`), checked in step whichever one it was
  used in, and the AFM window's five figures redraw in the new theme, with
  their black lines and grey captions taken from it.

## 0.1.13 (2026-10-27)

### Added

- The PCGrate header on a written `.ggp` is optional: `write_ggp(header=False)`,
  `GGP_WRITE_HEADER` in the metrology config, and a "Write the PCGrate header"
  checkbox on the Boundary tab, on by default. Whether PCGrate needs the header
  rests on the files found on disk rather than its documentation, and this is
  how to test it. Prompted by Aditi, whose script writes `.ggp` files with no
  header.
- Two-column line profiles (`x z`, as Gwyddion's profile export writes them)
  load as a one-line scan, with the width taken from the x column. The same
  surface exported as an image and as a profile averages to the same groove
  (`tests/metrology/test_line_profile.py`). From Aditi's changes to the
  groove-averaging script (`afm_scan_avg_a270.py`), which detect the two
  formats and take the scan width from the file.
- Groove orientation in the AFM pipeline: a sample mounted a degree or two
  off square is measured and, when it matters, corrected, with no rotating by
  eye in Gwyddion. `metrology.core.orientation` finds the grooves band by band,
  links them into tracks and fits one slope to all of them, giving the angle
  and its standard error; the correction shifts each row so the grooves line
  up and takes the pixel along the groove normal, which is exact for a
  grating. On a synthetic 30° grating rotated 3° the blaze angle comes back
  as 29.998° against 29.966° uncorrected, the period 315.00 nm against 315.43,
  and the whole-image groove depth to within 0.2% where uncorrected it reads
  32% shallow. The `groove_orientation` setting is `auto` by default: correct
  at 0.2° or more when that is three standard errors from zero; `always`,
  `detect` and `off` are the others. The angle is reported whether or not it
  was applied, in the analysis result, the results panel, the Import and
  Boundary tabs, a boundary profile's metrics (so the `.json` export) and the
  metrics sidecar. A new wiki page, *Groove orientation*, explains it.

- `load_scan_y_size` reads the slow-axis scan size from `.spm`, `.ibw` and
  Gwyddion text files, scaled to the lines actually recorded, and returns
  `None` rather than assuming a square scan when the file does not record it.
  A scan without one is reported as not measured.
- AFM scan-line scar repair, the step Gwyddion calls "Remove scars": a run of
  one to four lines standing off the lines either side of it is found after
  image flattening and either interpolated down its columns or dropped from row
  grouping (`scar_repair = 'none' | 'interpolate' | 'drop'`, default `none`,
  with `scar_threshold`, `scar_min_length`, `scar_max_width`). It is its own
  stage in `metrology.core.scars`, not an image-flattening method, because it
  is used together with one. The number of lines repaired is shown in the
  Import tab and written to the results panel, the summary file and the
  boundary metrics file. On the synthetic scan with seven lines scarred over a
  third of their length the mean blaze angle reads 29.731° against 29.896°
  clean and the averaged groove is 1.01 nm off; interpolated, 29.895° and
  0.006 nm. Lines are judged levelled by their median step rather than by
  `align_rows`, and a scar's shadow on a rotated grating is set aside.
- A region mask: drag on the image in the AFM window's Import tab to exclude a
  rectangle, whole scan lines or whole columns. It is stored as settings
  (`mask_rect`, `mask_rows`, `mask_cols`, in pixels; `MASK_*` in `config.py`) so
  a batch or CLI run reproduces it, and it is recorded wherever scar repair is.
  Masked lines join no row group and masked columns yield no grooves. Masked,
  a 150 nm particle that moved the mean blaze angle by 0.49 degrees has no
  influence left: the result equals the clean scan's under the same mask.
- Wiki page "Scars and masking".

- Each window carries a **Go** menu: it switches to the other mode and returns
  to the chooser, with `Ctrl+Shift+M` for the latter. The chooser was a
  one-way door — picking a mode closed it with no route onward — which is half
  a fix for the problem it was added to solve.
- Switching reuses a window that is already open instead of constructing a
  second one. The metrology window holds a loaded scan and its settings, so a
  switch that produced an empty copy would read as the work having been lost.
  A window that was closed comes back with its state, since closing does not
  destroy it while the launcher holds a reference.

### Changed

- `write_ggp` no longer ends the file with a line break after the last point.
  PCGrate rejects a `.ggp` that ends in one, as `np.savetxt` output does.
  Found by Aditi.
- The default analysis now corrects a groove rotation of 0.2° or more. A
  synthetic scan with none, including the committed fixture, is unaffected
  (it measures -0.002 ± 0.002° and is left alone). **The real scans have not
  been re-measured with it**, since none are on the machine this was written
  on, so the real-scan numbers quoted in the wiki (the 0.49° flattening span,
  the ICC range) predate it. Set `GROOVE_ORIENTATION = 'detect'` to see what it
  would do to a scan without changing anything.
- The mask is applied before image flattening, so `align_rows` and `plane`
  now skip NaN pixels; a scan with nothing masked levels exactly as before.
- The Import tab's y axis counts scan lines from the top, where line 0 was
  always drawn, so it reads the same line numbers the mask stores. It used to
  count from the bottom.
- With both of the above, a scan is prepared in this order: region mask,
  image flattening, scar repair, groove orientation, tip correction. Scars
  are repaired before the orientation correction shifts rows, and the mask
  is drawn and stored in pixels of the scan as loaded, which is why the
  Import tab draws the image before that correction and the profile after.

### Fixed

- The integral solver read the profile parameter backwards and solved every
  asymmetric groove as its mirror image. It placed the curve at `x = t P`
  where `docs/conventions.md` puts `t` along `-d̂`, so a `Blazed` grating
  sent its blaze to the wrong side of the normal while the scalar solver, on
  the same problem, sent it where `geometry.blaze_direction` says. At
  `Blazed(9)`, α = 40°, 550 nm, p = 1667 nm the integral put 0.56 in m = −1
  and now puts 0.80 in m = +1, beside scalar's 0.89. Symmetric profiles,
  including every sinusoid, are unchanged, which is why the cross-method
  tests never saw it; an asymmetric case now guards it.
- `.ggp` files and the metrology pipeline's `x_norm` advance along `+d̂`,
  which the PCGrate TASTE match fixes, so reading or writing one now reflects
  the points into `t` (`FromProfileData.along_dispersion` and
  `dispersion_axis`). A measured groove therefore reaches both solvers facing
  the way PCGrate sees it. The integral solver's results on a `.ggp` are
  unchanged, to 2e-14, because its two reflections cancel; the scalar
  solver's change, because it had been solving every measured asymmetric
  groove mirrored. `read_profile(path).t` is now `1 − x` reversed rather than
  the file's `x`, and the boundary `.json` keeps storing `x_norm`.

- **The slow-axis scan size ignored `\Aspect Ratio`, so the measured groove
  rotation was too small by that ratio on most scans.** Nanoscope writes the
  same number twice in `Scan Size` even for a rectangular scan and records the
  shape in `\Aspect Ratio`; `io/spm.py::_slow_size_um` took the second value
  at face value. 1013 of the 1245 scans in this project's archive are not
  1:1 -- 911 at 4:1, 68 at 8:1, 26 at 2:1 -- and since a rotation is an
  arctangent of a ratio of the two axes, each of those reported a rotation too
  small by its aspect ratio. Some then declined an orientation correction they
  needed, because the understated angle fell below the threshold.

  **This changes measured numbers.** Any slow-axis length, and anything
  derived from one, differs for a non-1:1 scan: a 1.5 um scan at 4:1 now
  reports 0.375 um of slow axis instead of 1.5. Blaze angles taken from the
  fast axis are unaffected, as are all 1:1 scans -- which is why nothing
  caught this, the TASTE fixture and the synthetic scan both being 1:1.

  Checked against Gwyddion, which reads the field and states the result as
  `# Height:` in its export: of the 70 archive scans with an export beside
  them, 3 agreed before the fix and 70 agree after. The 3 were the 1:1 ones.

  One trap is pinned by its own test. Two different fields are called
  `\Aspect Ratio`: the scan list states the shape as a ratio with a colon,
  while every plane section carries a bare number of the same name that is not
  a shape at all (0.352542 on the TASTE file). Reading the section's value in
  preference -- which is how every other field in this reader works -- turns
  that file's 1.57 um slow axis into 4.44 um.

## 0.1.12 (2026-10-24)

### Added

- Asylum Research `.ibw` files open directly, in the AFM window and through
  `load_afm_data`, with no Gwyddion export step: `metrology.io.ibw` reads Igor
  binary waves (version 5, either byte order) without a new dependency, takes
  the ZSensor channel (Height when there is none) in the chosen scan direction,
  and refuses a channel that is not in metres. **Not yet checked against a file
  from an instrument**: the tests build files to the specification, and a
  synthetic 25° blaze at 400 nm comes back as 24.81° and 400.29 nm through the
  full analysis.

- `gratinglab.measured.MeasuredEfficiency`, measured efficiency with an
  uncertainty on every point: sparse per order, as parallel `order`,
  `wavelength`, `value` and `sigma` float arrays, with a
  `MeasurementProvenance` naming the facility, campaign, polarization and
  mount. It is a separate type rather than an `EfficiencyScan` with error
  fields, because measured data has none of a model's dense-grid shape, and
  the `uncertainties` package does not become a dependency. A polarization
  that was not recorded stays `None` and is never defaulted, and a slightly
  negative value from a weak order is kept as measured.
  `MeasuredEfficiency.from_energies` converts photon energies with the
  constant the materials code uses.
- `compare.align` and `compare.records` take measurements beside scans, so
  measured, scalar and integral results share one `Comparison`.
  `Comparison.measured_order(m)` gives the points with their error bars for
  plotting, and `Comparison.residuals(measurement, method)` the model at each
  measured point with the residual, the pull in units of sigma and a
  `summary()` that reports chi-squared with its point count. The model must
  have been swept on the measured wavelengths (`wavelength_grid()`, or its
  union with a denser grid): nothing interpolates, and an off-grid point is
  refused by name. `sweep` refuses a measurement and says to pass it to
  `align`, since resampling sparse data onto a grid would invent points.
  Existing comparisons are unchanged.
- The PCGrate XML results dialect, ported from `als_eff_meas`:
  `io.efficiency_table.read_xml_table`, `xml_to_scan` and `read_xml_scan`.
  TE, TM and unpolarized all read; TM never could in the reader it came
  from. The file is read by position, as the original did, and its scan
  axis is not read, so the wavelengths come from the caller and must pair one
  to one with the scan points. An order a point does not list is recorded as
  non-propagating there.
- `tests/test_measured.py` holds a worked comparison against the ported ALS
  campaign (OGRE laminar grating I, October 2021). It needs `als_eff_meas`
  and the private beamline tree, and skips without them; neither MC1 nor
  MAC26 holds that tree, so it has not yet run.

## 0.1.11 (2026-10-24)

### Added

- `corner_grading=p` on the integral solver: a corner-graded boundary mesh
  (Kress's sigmoidal transformation, M&P §4.6.6) for perfectly conducting
  gratings with corners. Cornered TM converged at first order on the
  equal-arc mesh; with `corner_grading=4` its energy-balance deviation is about
  1e-5 at 256 points on a lamellar, an ideal sawtooth and a 29.5°/70.5° blaze,
  against 2e-3 to 3e-2 before, and reciprocity improves by the same factor. It
  is opt-in, the default results are unchanged bit for bit, and a profile with
  no corner keeps the equal-arc mesh whatever is passed. It serves
  `conductivity="tabulated"` too, where `R + A` reaches 2e-6 to 3e-5 at 512
  points on a visible-light metal and on conical X-ray lamellar and blazed
  gratings, against 5e-3 to 0.16 on the equal-arc mesh. That needed two
  corrections the perfectly conducting solve does not use, a singularity
  subtraction of the double layer at corners and the tangential derivative
  taken on the assembled trace. The measurements are in
  `docs/theory/integral.md` §5 and `docs/findings.md`.
- `BoundaryCurve.polygon`: a graded mesh carries the vertices it lies on.
- `Profile.boundary(n, grading=p)`, which every built-in profile accepts, and
  `BoundaryCurve.graded`. A profile written against the older `boundary(n)`
  signature still works with the default mesh.
- The Setup tab acts on the material library instead of only describing it.
  **Add material…** picks a CXRO, refractiveindex.info or PCGrate table, asks
  its coating name, reads it to prove it is usable and copies it into your
  library; **Rescan library** re-reads the directories after a change made
  outside the window; **Open library folder** opens your library, creating it
  first. Both changes reach the geometry dock's Coating dropdown at once, which
  before needed a restart, and a selected coating that disappears falls back to
  "(none)" and says so. The page's links now open in the system browser, and
  its provenance section cites the kinds of table actually installed rather
  than Henke for every one.
- `materials.install(path, name=None, overwrite=False)`, the same install from
  Python. An unreadable table is refused before it reaches the library.
- Themes: **View → Theme** offers System (follows the operating system's light
  or dark setting, live), Light, Dark, Solarized Light, Solarized Dark and High
  contrast, remembered between runs and shared by both windows. Light is the
  look the windows had before, colour for colour. Every theme's text meets
  WCAG AA (4.5:1) and every plotted line 3:1, which `tests/test_gui_theme.py`
  asserts. The palette, every plot, the provenance panel, the Setup and theory
  pages and the geometry views all restyle in place.

- A **Corner mesh** selector on the Integral tab: off (the equal-arc mesh,
  still the default) or a grading order from 2 to 6, with a note on what it
  does. The form checks the graded mesh's own resolution floor, whose
  coarsest spacing is about twice the mean, and refuses an order that would
  put nodes closer than double precision separates, each on the field that
  caused it, using the solver's own check.

### Changed

- Diffraction orders are coloured by sign, cool for negative, warm for
  positive and neutral for m = 0, instead of from matplotlib's ten-colour
  cycle, which drew a sixteen-order scan with repeats (m = -3 and m = +7 were
  the same orange). An order keeps its colour when others are hidden, and the
  order list shows each line's colour beside its entry. The legend moved
  outside the axes, where it no longer covers the curves it names.
- The geometry dock's four groups share one label column, so every input
  starts at the same offset (they sat up to 64 px apart), and switching mount
  no longer moves them.
- The Grating Geometry tab: the 3D box fills more of its panel (a uniform
  zoom, so angles stay exact) with five ticks a side instead of nine; the
  cross-section's order labels are pushed outward along their own rays until
  none overlaps another or the title, where they used to stack at the top of
  the arc; the 3D cone-axis label moved off the tip where the orders
  cluster; and the Wavelength box is two compact rows with the scan's ends
  shown, giving the captions beside it the width.

## 0.1.10 (2026-10-23)

### Added

- `gratinglab-app`, a chooser that asks which window you want, and the single
  application bundle that launches it. Both halves have always been this one
  package, but the desktop layer shipped two console scripts and so two icons,
  the AFM one still called "AFM Blaze Meas" with the bundle id
  `org.jamccoy.afmblazemeas`, all of it inherited from the repository the
  metrology was merged from. Spotlight indexed it as `AFMBlazeMeas`, which
  sorts nowhere near GratingLab and names a project that no longer exists, so
  the half of the package in regular use was the half that could not be found
  — including by its author, looking for the AFM analysis inside the
  efficiency window. `tools/apps.py bundle --app gratinglab` now builds one
  `GratingLab.app` (`org.gratinglab.app`) that opens the chooser, and the
  chooser opens either window in the same process. The two direct scripts are
  unchanged.
- Bundles that skip the chooser are still available as `--app efficiency` and
  `--app metrology`, renamed "GratingLab Efficiency" and "GratingLab AFM" with
  `org.gratinglab.*` identities. Neither is built by default, so the Dock gets
  one icon.

- `flatten_profile` takes `return_report=True` and returns a
  `FlatteningReport` beside the flattened profile: the method and polynomial
  order actually used, how many features the background was fitted through,
  whether edge exclusion was skipped, and the RMS scatter of those features
  about the background they produced. The keyword follows
  `find_groove_positions`' `return_n_edge_rejected` and is off by default, so
  two-value unpacking keeps working and the GUI needed no change.
- The blaze-angle analysis asks for a report per row group and the per-sample
  summary records the aggregate. `analysis_data_*.csv` gains `Flatten_method`,
  `Flatten_fallback_groups`, `Flatten_residual_nm` and
  `Flatten_residual_groups`, appended so earlier columns keep their positions,
  and the text summary says whether every row group got the method asked for.
  A row group levelled by a fallback can now be found in a file afterwards
  instead of only in the console of the run that produced it.
- `Flatten_residual_nm` is the new diagnostic: how far the lands lie from the
  background fitted through them, in nanometres, and so how much the plane
  every blaze angle is quoted against deserves to be trusted. It is the worst
  row group's rather than the mean, since the weakest reference is the one that
  matters. It is absent for `linear` and `polynomial`, whose residual would
  describe the groove depth rather than the reference, and groups whose fit had
  no spare features are excluded and counted separately — three lands and a
  quadratic give zero by arithmetic, not by flatness.

### Changed

- `flatten_profile`'s fallbacks raise a `UserWarning` instead of printing to
  standard output. A print scrolls past in a batch run with nothing able to
  catch it; a warning can be turned into an error, counted, or routed to a log
  by whatever drives the pipeline. The suite runs with `filterwarnings =
  error`, so no test can now pass on a background fitted by a method it did not
  ask for — which is also how this change was checked: the full suite still
  passes, so nothing in it was flattening by fallback.

## 0.1.9 (2026-10-23)

### Changed

- The PyPI keywords no longer lead with x-ray work or name PCGrate. Nothing in
  the solvers or the metrology assumes a wavelength band — the grating equation
  carries none, and the materials layer reads CXRO x-ray tables and
  refractiveindex.info ultraviolet-to-infrared tables alike — so the old list
  told a reader the in-plane half of the package was not meant for them.
  `x-ray` is still there, among the bands rather than ahead of them, and
  `optics`, `diffraction grating`, `diffraction efficiency`, `integral method`,
  `groove profile`, `ultraviolet` and `infrared` are new. `pcgrate` is gone:
  it is a program this project validates against, not a feature of this one.
  `CITATION.cff` gains the same balance.
- Three classifiers added: `Operating System :: OS Independent`, which CI
  demonstrates on three platforms, and `Topic :: Scientific/Engineering ::
  Information Analysis` and `:: Visualization` beside Physics. There is no
  trove classifier for optics, and no Qt environment classifier is claimed,
  because a classifier cannot be conditional on an extra and a default install
  pulls no toolkit.
- The README names [endstation](https://pypi.org/project/endstation/) as what
  gratinglab is built on and links its PyPI page rather than only its
  repository, in the dependency paragraph and in the licence table. A reader on
  gratinglab's project page who wants the shared scaffolding wants the package,
  not the source tree.
- The README's licence section, which is the PyPI project page, was the single
  line "BSD-3-Clause." It now states the copyright, what the licence permits
  (commercial and closed-source use, no copyleft reach), what it requires
  (notice retention, and the no-endorsement clause), and that there is no
  warranty — which matters more than usual while the solvers are experimental.
  It adds how to cite a version, a table of the licences each extra brings in,
  the LGPL position of the `gui` extra and why PySide6 rather than PyQt6, and
  the two things the licence does not cover: optical constant tables, whose
  terms belong to whoever published them, and the measurement data, which is
  not ours to publish.

- The metrology window's Flattening page explains the levelling it documents
  rather than only tabulating it: why a background has to be removed at all
  (the substrate plane is the reference a blaze angle is quoted against, and
  an error in it is an error in every angle), why fitting through the lands is
  not the same as fitting through the whole trace, and where the proof that
  image flattening is free stops holding. It also documents the third
  levelling, the endpoint flattening applied on PCGrate export, which was
  described only in `docs/theory/metrology.md`; the page previously said there
  were two stages.
- The same page now states the `level_grooves` feature-detection criteria
  (half a period of separation, 20% of the height range in prominence), the
  shipped defaults including `FLATTEN_FEATURE = 'peaks'`, the fallbacks taken
  when too few features are found, and the fact that `level_grooves` needs a
  period estimate, so the period used to level a profile is not independent of
  the period the run reports. `tests/metrology/test_wiki.py` pins each of
  these against the code.

### Fixed

- `flatten_profile`'s `level_grooves` method no longer fits its background to
  whatever survived edge exclusion while reporting that it had used every
  feature. Edge exclusion runs after feature detection, and on a trace whose
  features sit near the ends it could leave one point, or none; the arrays had
  already been overwritten, so the fit used the remnant and the message saying
  otherwise was wrong. The exclusion is now skipped, with an accurate warning,
  whenever it would leave fewer features than the requested order needs.
- The same method no longer asks numpy for a polynomial the feature set cannot
  determine. The guard admitted two features while `FLATTEN_POLY_ORDER`
  defaults to 2, and a degree-k fit needs k+1 points, so the background came
  back rank-deficient behind a `RankWarning` that nothing was reading. The
  order is reduced to what the features support and the reduction is reported.
  Both paths produced a background that looked like a fit and was not one,
  which matters because flattening sets the plane every blaze angle on the
  scan is quoted against. `tests/metrology/test_flatten_profile.py` covers
  them; the four tests that pin the fixes fail against the previous code.

- The Flattening page's method table marked `level_grooves` as the default in
  a row that also listed its three feature choices, which read as though
  `both` were the default feature. It is `peaks`.

- The README and the docstrings name `tools/apps.py`, the script that builds
  the icons and the macOS bundles. They still named `tools/make_app.py` and
  `tools/make_icon.py`, which were merged into it, so every command the
  documentation gave for building a bundle or regenerating an icon failed. The
  README also now says that a bundle execs the console script in the
  checkout's virtualenv rather than freezing one, so it does not survive being
  copied to another machine, and names `tools/apps.py check`, which reports
  that breakage.

## 0.1.8 (2026-10-22)

### Added

- This changelog, linked from the README and the PyPI project page, and a
  versioning policy in `docs/roadmap.md` saying what 0.2 and 1.0 will mean.
  `tests/test_changelog.py` fails if the current version has no section.

### Changed

- The wiki's generated Home page matches the README's opening and no longer
  says its pages come from `docs/` alone.

### Fixed

- On Python 3.11 the `gui` extra no longer installs PySide6 6.12.0, which
  aborts the interpreter at exit (`Fatal Python error: bool_dealloc`) after
  heavy use of the windows. Versions 6.9 to 6.11 are unaffected, and on Python
  3.12 and later the bug is harmless, so the exclusion applies to that one
  release on 3.11 only.

## 0.1.7 (2026-10-22)

### Changed

- The README, every page under `docs/`, the metrology window's help pages and
  the docstrings are rewritten in plain prose. No code changed: each module's
  syntax tree with its docstrings blanked is identical to 0.1.6's.
- The README describes the AFM metrology as the part in regular use and marks
  the scalar and integral solvers as experimental, since they pass their test
  suite but have not yet been used for real analysis.
- Figures derived from PCGrate's output are no longer quoted in the public
  documentation. The comparisons against it are still described, as against an
  independent integral-method code on the private reference corpus.

### Fixed

- `docs/metrology/README.md` said the SEM of the row-group analysis scales as
  1/√N and that the row groups are treated as independent. Comparisons use the
  ICC-corrected SEM and the effective sample size, and the page now says so.
- The disagreement between the fitted facet angle and the depth-implied blaze
  angle of the TASTE scan was quoted as 3.6σ in three places, although
  `findings.md` explains that sigma is the wrong measure for it. It is now
  given as the 7.6° gap.
- Four docstrings were wrong: an unclosed code span in `gui/integral_options`,
  a claim in `gui/qt/scalar_tab` that no second solver tab exists, "both
  actions" for four buttons in the Boundary tab, and a cross-reference to a
  renamed section.

## 0.1.6 (2026-10-22)

### Added

- Asymmetric tip shapes. Each flank of the tip has its own half angle
  (`tip_half_angle_right_deg`; `None` keeps the symmetric cone), so a pyramidal
  probe's cross-section in the scan plane can be modelled.
  `gratinglab.metrology.core.tip.TIP_PRESETS` holds Bruker's ScanAsyst-Air
  scanned across the cantilever and along it in both orientations, and the
  metrology window has a Tip shape picker.
- The GitHub wiki also carries the metrology window's help pages, published as
  `AFM-<slug>`.

### Fixed

- Tip erosion now uses the reflected tip. The difference is invisible for a
  symmetric tip; with an asymmetric one the previous form gave a looser bound
  whose re-imaging did not reproduce the image.

## 0.1.5 (2026-10-22)

### Added

- Swath statistics (`gratinglab.metrology.boundary.swath_statistics`): the
  averaged groove is built separately for each horizontal band of scan rows
  and compared, reporting the shape spread between swaths, the groove-to-groove
  spread within one, per-swath metrics, the lateral shift down the scan, and how
  far the whole-scan groove lies from the swaths' mean. The Boundary tab has a
  "Swath statistics…" dialog with a per-swath CSV export.

## 0.1.4 (2026-10-22)

### Added

- A versioned boundary format, `gratinglab.io.boundary`: `.json` carrying the
  period, groove count, metrics and provenance, plus a `.csv` table. The
  Boundary tab exports `.ggp`, `.json` or `.csv`, and "Send to efficiency
  window" opens the groove there with its period.
- Tip correction controls in the metrology window.

### Fixed

- The Qt windows run Python's cycle collector on the GUI thread only. Garbage
  collection on a worker thread could free Qt objects there, which segfaulted on
  macOS and aborted the interpreter at exit on Python 3.11.

## 0.1.3 (2026-10-22)

### Fixed

- Groove averaging skips grooves that the scan edge cuts into
  (`average_grooves(..., require_full_period=True)`). A partial groove at the
  edge of a scan had been included in the average and distorted the exported
  shape.

## 0.1.2 (2026-10-22)

### Changed

- The version is written once, in `gratinglab.__version__`; `pyproject.toml`
  reads it from there.

## 0.1.1 (2026-10-21)

### Changed

- Requires endstation 0.2.2, which fixed its own encoding warnings.
- The README shows how to install with uv and links to PyPI, the
  documentation, the releases and the issue tracker.

### Fixed

- The critical angle is reported only where the refractive index is near 1,
  and is computed exactly there.

## 0.1.0 (2026-10-21)

First release on PyPI.

- AFM groove metrology (`gratinglab.metrology`): blaze angles per groove from
  Nanoscope `.spm` or Gwyddion text scans, row-group statistics with the
  correlation (ICC) correction, an averaged groove exported as a PCGrate `.ggp`
  boundary, and tip erosion with a certainty map.
- Scalar and integral-method efficiency solvers, the latter with perfect and
  finite conductivity, a comparison harness that also accepts imported
  efficiency tables, and a convergence harness.
- A materials layer reading CXRO exports, refractiveindex.info files and
  PCGrate `.ari` tables from user libraries; no optical constant tables are
  distributed.
- Resolving power from the measured groove count.
- Qt windows for the efficiency solvers and for the metrology.
