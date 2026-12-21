# Python API reference

This page lists every public name in gratinglab's Python interface: what
each module exports, with its signature and the first paragraph of its
docstring. [`python.md`](python.md) is the tour and [`examples/`](../examples/)
the runnable scripts; this page is where to look a name up. Lengths are in nm
and angles in degrees at the interface, as [`conventions.md`](conventions.md)
defines.

The page is generated from the source by `tools/api_reference.py`, and
`tests/test_api_reference.py` fails when the two disagree, so edit the
docstrings, not this file. The project is before 1.0, so these names can
change in a minor release; the [changelog](../CHANGELOG.md) says when one does.

## Contents

- The grating, the light and the result: [`gratinglab.problem`](#gratinglabproblem), [`gratinglab.profiles`](#gratinglabprofiles), [`gratinglab.illumination`](#gratinglabillumination), [`gratinglab.result`](#gratinglabresult)
- Solving and comparing: [`gratinglab.solvers`](#gratinglabsolvers), [`gratinglab.compare`](#gratinglabcompare), [`gratinglab.convergence`](#gratinglabconvergence), [`gratinglab.checks`](#gratinglabchecks), [`gratinglab.resolution`](#gratinglabresolution), [`gratinglab.geometry`](#gratinglabgeometry)
- Materials and coatings: [`gratinglab.materials`](#gratinglabmaterials), [`gratinglab.materials.cc0`](#gratinglabmaterialscc0), [`gratinglab.materials.epics`](#gratinglabmaterialsepics), [`gratinglab.materials.typical`](#gratinglabmaterialstypical), [`gratinglab.materials.factors`](#gratinglabmaterialsfactors), [`gratinglab.mirror`](#gratinglabmirror)
- Measurements and files: [`gratinglab.measured`](#gratinglabmeasured), [`gratinglab.io.boundary`](#gratinglabioboundary), [`gratinglab.io.ggp`](#gratinglabioggp), [`gratinglab.io.efficiency_table`](#gratinglabioefficiency_table), [`gratinglab.io.txl`](#gratinglabiotxl)
- Groove metrology: [`gratinglab.metrology`](#gratinglabmetrology), [`gratinglab.metrology.boundary`](#gratinglabmetrologyboundary)
- Housekeeping: [`gratinglab.updates`](#gratinglabupdates)

## The package itself: `gratinglab`

What a script needs is importable from the package itself. Each name is documented under the module that exports it:

| Name | Documented under |
|---|---|
| `Problem` | [`gratinglab.problem`](#gratinglabproblem) |
| `ConformalLayer` | [`gratinglab.problem`](#gratinglabproblem) |
| `Blazed` | [`gratinglab.profiles`](#gratinglabprofiles) |
| `Lamellar` | [`gratinglab.profiles`](#gratinglabprofiles) |
| `Sinusoidal` | [`gratinglab.profiles`](#gratinglabprofiles) |
| `Trapezoidal` | [`gratinglab.profiles`](#gratinglabprofiles) |
| `Illumination` | [`gratinglab.illumination`](#gratinglabillumination) |
| `Polarization` | [`gratinglab.illumination`](#gratinglabillumination) |
| `solve` | [`gratinglab.solvers`](#gratinglabsolvers) |
| `get_solver` | [`gratinglab.solvers`](#gratinglabsolvers) |
| `available_solvers` | [`gratinglab.solvers`](#gratinglabsolvers) |
| `sweep` | [`gratinglab.compare`](#gratinglabcompare) |
| `align` | [`gratinglab.compare`](#gratinglabcompare) |
| `Mirror` | [`gratinglab.mirror`](#gratinglabmirror) |
| `materials` | [`gratinglab.materials`](#gratinglabmaterials) |
| `EfficiencyScan` | [`gratinglab.result`](#gratinglabresult) |
| `OrderEfficiency` | [`gratinglab.result`](#gratinglabresult) |
| `Provenance` | [`gratinglab.result`](#gratinglabresult) |
| `MeasuredEfficiency` | [`gratinglab.measured`](#gratinglabmeasured) |
| `MeasurementProvenance` | [`gratinglab.measured`](#gratinglabmeasured) |
| `ResolvingPower` | [`gratinglab.resolution`](#gratinglabresolution) |
| `resolving_power` | [`gratinglab.resolution`](#gratinglabresolution) |

## The grating, the light and the result

### `gratinglab.problem`

The physical problem: what the grating is, independent of how it is solved.

#### `Problem`

`class Problem(BaseModel)`

A grating, in physical terms.

Fields:

- `period: float = Field(gt=0.0, description='Groove spacing, nm')`
- `profile: AnyProfile = Field(discriminator=None)`
- `coating: str | None = None`
- `substrate: str | None = None`
- `roughness: float = ...`
- `n_grooves: int | None = Field(default=None, gt=0)`
- `layers: tuple[ConformalLayer, ...] = ()`

Methods and properties:

- `depth` (property): Peak-to-valley groove depth in nm.
- `height_nm(t) -> 'object'`: Profile height in nm at normalised position `t`.

#### `ConformalLayer`

`class ConformalLayer(BaseModel)`

A layer deposited on the grating, following its groove.

Fields:

- `material: str`
- `thickness: float = Field(gt=0.0, description='Along the surface normal, nm')`

#### `AnyProfile`

`AnyProfile = Union[Blazed, Lamellar, Sinusoidal, Trapezoidal, FromProfileData]`

### `gratinglab.profiles`

Groove profiles, in the four representations the solver methods need.

#### `Profile` (defined in `gratinglab.profiles._types`)

`class Profile(Protocol)`

The interface every groove profile provides.

Methods and properties:

- `depth` (property): Peak-to-valley height, in units of the period.
- `height(t: ArrayLike) -> NDArray[np.float64]`: Profile height at normalised position `t`, periodic in `t`.
- `slope(t: ArrayLike) -> NDArray[np.float64]`: dy/dt.
- `slice_layers(n: int) -> tuple[Layer, ...]`: Piecewise-constant slabs, bottom to top.
- `boundary(n: int, *, grading: int=0) -> BoundaryCurve`: Parametrised boundary with outward normals and arc-length weights.
- `is_single_valued() -> bool`: False for undercut profiles, which RCWA tolerates and C-method cannot.

#### `Layer` (defined in `gratinglab.profiles._types`)

`class Layer`

One piecewise-constant slab of an RCWA discretisation.

Fields:

- `y_lower: float`
- `y_upper: float`
- `intervals: tuple[tuple[float, float], ...]`

Methods and properties:

- `thickness` (property)
- `fill_factor` (property): Fraction of the period occupied by grating material.

#### `BoundaryCurve` (defined in `gratinglab.profiles._types`)

`class BoundaryCurve`

A parametrised boundary over one period, for integral-equation solvers.

Fields:

- `t: NDArray[np.float64]`
- `y: NDArray[np.float64]`
- `nx: NDArray[np.float64]`
- `ny: NDArray[np.float64]`
- `ds: NDArray[np.float64]`
- `graded: bool = False`
- `polygon: tuple[NDArray[np.float64], NDArray[np.float64]] | None = None`

Methods and properties:

- `arc_length` (property)

#### `ProfileRepresentationError` (defined in `gratinglab.profiles._types`)

`class ProfileRepresentationError(NotImplementedError)`

A profile cannot be expressed in the representation a solver asked for.

#### `Blazed` (defined in `gratinglab.profiles._shapes`)

`class Blazed(_BaseProfile)`

Sawtooth groove, the workhorse of blazed reflection gratings.

Fields:

- `blaze_angle: float = ...`
- `antiblaze_angle: float = ...`

Methods and properties:

- `depth` (property)
- `apex` (property): Normalised position of the facet crest.
- `has_vertical_facet` (property)
- `height(t: ArrayLike) -> NDArray[np.float64]`
- `slope(t: ArrayLike) -> NDArray[np.float64]`
- `boundary(n: int, *, grading: int=0) -> BoundaryCurve`: Exact sawtooth polygon.

#### `Lamellar` (defined in `gratinglab.profiles._shapes`)

`class Lamellar(_BaseProfile)`

Rectangular (binary, laminar) groove.

Fields:

- `depth_fraction: float = Field(gt=0.0, description='Depth / period')`
- `duty_cycle: float = ...`

Methods and properties:

- `depth` (property)
- `height(t: ArrayLike) -> NDArray[np.float64]`
- `slope(t: ArrayLike) -> NDArray[np.float64]`
- `boundary(n: int, *, grading: int=0) -> BoundaryCurve`: Exact rectangular polygon; both sidewalls are genuine vertical segments.

#### `Trapezoidal` (defined in `gratinglab.profiles._trapezoid`)

`class Trapezoidal(_BaseProfile)`

Lamellar groove with sloped sidewalls and rounded corners.

Fields:

- `depth_fraction: float = Field(gt=0.0, description='Depth / period')`
- `duty_cycle: float = ...`
- `sidewall_angle: float = ...`
- `corner_radius: float = ...`

Methods and properties:

- `depth` (property)
- `wall_run` (property): Horizontal distance a sidewall covers, normalised.
- `wall_length` (property): Slant length of one sidewall, normalised.
- `has_vertical_sidewall` (property)
- `ridge_top_width` (property): Width of the crest, normalised.
- `ridge_base_width` (property): Width of the ridge where it meets the floor, normalised.
- `floor_width` (property): Width of the trench floor, normalised.
- `max_corner_radius` (property): Largest fillet the three flats and the sidewall leave room for.
- `height(t: ArrayLike) -> NDArray[np.float64]`
- `slope(t: ArrayLike) -> NDArray[np.float64]`: dy/dt, analytic on the flats, the sidewalls and the fillets alike.
- `boundary(n: int, *, grading: int=0) -> BoundaryCurve`: Exact polygon when unrounded; the fillets sampled finely when not.

#### `Sinusoidal` (defined in `gratinglab.profiles._shapes`)

`class Sinusoidal(_BaseProfile)`

Holographic (sinusoidal) groove, smooth and therefore suited to the C-method.

Fields:

- `depth_fraction: float = Field(gt=0.0, description='Peak-to-valley / period')`

Methods and properties:

- `depth` (property)
- `height(t: ArrayLike) -> NDArray[np.float64]`
- `slope(t: ArrayLike) -> NDArray[np.float64]`

#### `FromProfileData` (defined in `gratinglab.profiles._shapes`)

`class FromProfileData(_BaseProfile)`

A measured profile, from AFM or from PCGrate's `.ggp` polygonal border.

Fields:

- `t: tuple[float, ...]`
- `y: tuple[float, ...]`
- `blaze_angle: float | None = None`

Methods and properties:

- `from_measurements(x_nm: ArrayLike, y_nm: ArrayLike, period_nm: float, *, blaze_angle: float | None=None) -> 'FromProfileData'` (classmethod): Normalise a measured profile in nm, referencing its minimum to zero.
- `along_dispersion(x: ArrayLike, y: ArrayLike, *, blaze_angle: float | None=None) -> 'FromProfileData'` (classmethod): A profile from points that advance along `+d-hat`.
- `dispersion_axis() -> tuple[NDArray[np.float64], NDArray[np.float64]]`: The points as `(x, y)` advancing along `+d-hat`, as a `.ggp` holds them.
- `depth` (property)
- `height(t: ArrayLike) -> NDArray[np.float64]`
- `is_single_valued() -> bool`: A measured boundary that doubles back in `t` is undercut.
- `apex` (property): Normalised position of the highest measured point.
- `boundary(n: int, *, grading: int=0) -> BoundaryCurve`: Resample the stored polygon at equal arc length, or graded.

### `gratinglab.illumination`

Incident-wave geometry, stored once and expressible in every community's angles.

#### `Illumination`

`class Illumination(BaseModel)`

Direction and polarization of the incident plane wave.

Fields:

- `alpha_deg: float = Field(description='Azimuthal incidence angle, degrees')`
- `gamma_deg: float = ...`
- `polarization: Polarization = 'TE'`

Methods and properties:

- `classical(alpha: float, polarization: Polarization='TE') -> 'Illumination'` (classmethod): In-plane mount: the plane of incidence is perpendicular to the grooves.
- `conical(theta: float, phi: float, polarization: Polarization='TE') -> 'Illumination'` (classmethod): General conical mount, in the polar/azimuth angles common to RCWA codes.
  - `theta`: Polar angle from the grating normal, degrees.
  - `phi`: Azimuth of the plane of incidence, degrees, measured from the -\hat{d} (anti-dispersion) direction.
- `offplane(graze: float, azimuth: float, polarization: Polarization='TE') -> 'Illumination'` (classmethod): Extreme off-plane mount, in the angles used by the X-ray community.
  - `graze`: Half-cone opening angle \gamma, degrees: the angle between the incident wave and the grooves (ISSI §2.1).
  - `azimuth`: Azimuthal angle \alpha, degrees.
- `littrow(order: int, wavelength: float, period: float, graze: float=90.0, polarization: Polarization='TE') -> 'Illumination'` (classmethod): The Littrow mount for one order at one wavelength.
  - `order`: Diffraction order m.
  - `wavelength, period`: In nm, or any unit the two share.
  - `graze`: Half-cone angle \gamma, degrees.
- `from_direction_cosines(ux: float, uy: float, uz: float, polarization: Polarization='TE') -> 'Illumination'` (classmethod): Build from an incident direction vector (need not be normalised).
- `alpha` (property): Azimuthal incidence angle in radians.
- `gamma` (property): Half-cone angle in radians.
- `sin_alpha` (property)
- `cos_alpha` (property)
- `sin_gamma` (property)
- `is_in_plane` (property): True for a classical mount, to floating-point tolerance.
- `direction_cosines` (property): Unit vector along \mathbf{k}_i, in the `(x, y, z)` frame.

#### `Polarization`

`Polarization = Literal['TE', 'TM', 'unpolarized']`

### `gratinglab.result`

Solver output, and the provenance that makes it citable.

#### `Provenance`

`class Provenance`

Where a number came from and whether it can be defended.

Fields:

- `method: str`
- `version: str = 'unknown'`
- `source: str | None = None`
- `truncation: int | None = None`
- `converged: bool | None = None`
- `wall_time_s: float | None = None`
- `warnings: tuple[str, ...] = ()`
- `notes: dict[str, Any] = field(default_factory=dict)`

Methods and properties:

- `is_defensible` (property): True only if convergence was demonstrated.
- `with_warning(message: str) -> 'Provenance'`: Return a copy carrying an additional warning.

#### `OrderEfficiency`

`class OrderEfficiency`

Efficiencies for every order at a single wavelength.

Fields:

- `wavelength: float`
- `orders: NDArray[np.int64]`
- `efficiency: NDArray[np.float64]`
- `propagating: NDArray[np.bool_]`
- `provenance: Provenance`

Methods and properties:

- `total` (property): Sum over propagating orders.
- `propagating_orders` (property)
- `energy_balance_error() -> float`: `|total - 1|`, the lossless self-check.

#### `Transmission`

`class Transmission`

Orders transmitted into the substrate, beside the reflected ones.

Fields:

- `orders: NDArray[np.int64]`
- `efficiency: NDArray[np.float64]`
- `propagating: NDArray[np.bool_]`

Methods and properties:

- `total` (property): Summed transmitted efficiency over propagating orders, per wavelength.
- `order(m: int) -> NDArray[np.float64]`: Transmitted efficiency of order `m` across the scan.

#### `EfficiencyScan`

`class EfficiencyScan`

Efficiency over a wavelength scan at fixed geometry.

Fields:

- `wavelengths: NDArray[np.float64]`
- `orders: NDArray[np.int64]`
- `efficiency: NDArray[np.float64]`
- `propagating: NDArray[np.bool_]`
- `provenance: Provenance`
- `absorption: 'NDArray[np.float64] | None' = None`
- `transmission: 'Transmission | None' = None`

Methods and properties:

- `at(wavelength: float) -> OrderEfficiency`: Nearest sampled wavelength.
- `order(m: int) -> NDArray[np.float64]`: Efficiency of order `m` across the scan.
- `total` (property): Summed efficiency over propagating orders, per wavelength.
- `to_records() -> list[dict[str, Any]]`: Tidy long-form records: one row per (wavelength, order).

## Solving and comparing

### `gratinglab.solvers`

Solver backends.

#### `Capabilities` (defined in `gratinglab.solvers.base`)

`class Capabilities`

What a backend can do, declared rather than discovered.

Fields:

- `name: str`
- `conical: bool = True`
- `polarizations: tuple[Polarization, ...] = ('TE', 'TM', 'unpolarized')`
- `accuracy_knob: str | None = None`
- `rigorous: bool = True`
- `handles_undercut: bool = False`
- `reports_progress: bool = False`
- `handles_layers: bool = False`
- `accuracy_ceiling: int | None = None`

Methods and properties:

- `check(problem: Problem, illumination: Illumination) -> None`: Raise `UnsupportedConfiguration` if this case is out of scope.

#### `Progress` (defined in `gratinglab.solvers.base`)

`Progress = Callable[[int, int], None]`

#### `SolveCancelled` (defined in `gratinglab.solvers.base`)

`class SolveCancelled(Cancelled)`

Raised by a caller's progress callback to abandon a solve.

#### `Solver` (defined in `gratinglab.solvers.base`)

`class Solver(Protocol)`

What every backend provides.

Fields:

- `capabilities: Capabilities`

Methods and properties:

- `solve(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, **options) -> EfficiencyScan`: Efficiency over a wavelength scan at fixed geometry.

#### `UnsupportedConfiguration` (defined in `gratinglab.solvers.base`)

`class UnsupportedConfiguration(NotImplementedError)`

A solver was asked for something outside its declared capabilities.

#### `available_solvers` (defined in `gratinglab.solvers.base`)

`available_solvers() -> tuple[str, ...]`

Every registered solver name, sorted.

#### `get_solver` (defined in `gratinglab.solvers.base`)

`get_solver(name: str) -> Solver`

Look up a registered solver by name.

#### `register` (defined in `gratinglab.solvers.base`)

`register(solver: Solver) -> Solver`

Register a solver under its declared name. Usable as a decorator.

#### `solve`

`solve(problem, illumination, wavelengths, method: str='scalar', **options)`

Efficiency over `wavelengths` by the solver named `method`.

#### `CMethodSolver` (defined in `gratinglab.solvers.cmethod`)

`class CMethodSolver`

The C-method for single-valued profiles with a finite slope.

Methods and properties:

- `solve(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, truncation: int=32, conductivity: Literal['perfect', 'tabulated']='perfect', progress: 'Progress | None'=None) -> EfficiencyScan`: Efficiency over a wavelength scan at fixed geometry.
  - `truncation`: `N`: harmonics ``c - N ..
  - `conductivity`: `"perfect"` or `"tabulated"`, as for the integral solver.
  - `progress`: Per-wavelength callback under the contract in `Solver`.

#### `cmethod` (defined in `gratinglab.solvers.cmethod`)

`cmethod = register(CMethodSolver())`

#### `ScalarSolver` (defined in `gratinglab.solvers.scalar`)

`class ScalarSolver`

Kirchhoff scalar diffraction from a surface-relief grating.

Methods and properties:

- `solve(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, quadrature_points: int=2048, roughness_model: 'RoughnessModel'='nevot-croce', reflectivity_model: 'ReflectivityModel'='local', visibility: 'Visibility'='facet-normal', progress: 'Progress | None'=None) -> EfficiencyScan`: Efficiency over a wavelength scan.
  - `quadrature_points`: Samples per period for the Fourier integral.
  - `roughness_model`: How `Problem.roughness` damps the reflectivity: `"nevot-croce"` (default), `"debye-waller"`, or `"none"`.
  - `reflectivity_model`: How reflectivity is resolved across the groove cycle.
  - `visibility`: Which shadows the masks above can see.
  - `progress`: Called `(0, n)` before the first wavelength and `(k, n)` after each one, per the contract in `Solver`.

#### `IntegralSolver` (defined in `gratinglab.solvers.integral`)

`class IntegralSolver`

Boundary-integral (Nystrom) solver for gratings in any mount.

Methods and properties:

- `solve(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, boundary_points: int=400, spectral_terms: int | None=None, conductivity: Literal['perfect', 'tabulated']='perfect', corner_grading: int=4, profile_smoothing: "float | Literal['auto'] | None"=None, workers: int=1, blas_threads: int | None=1, progress: 'Progress | None'=None) -> EfficiencyScan`: Efficiency over a wavelength scan at fixed geometry.
  - `boundary_points`: Number of equal-arc-length nodes on one groove period.
  - `spectral_terms`: Truncation of the kernel's spectral sums.
  - `conductivity`: `"perfect"` selects a perfectly conducting boundary, with efficiencies relative to a perfect reflector.
  - `corner_grading`: `p` from 2 to 6 grades the nodes towards the profile's corners with Kress's sigmoidal transformation of order `p`, which is what a cornered profile needs for TM (and, with finite conductivity, both polarizations) to converge faster than first order.
  - `profile_smoothing`: How a measured groove (`FromProfileData`) is meshed under `conductivity="tabulated"`.
  - `workers`: Threads solving wavelengths concurrently.
  - `blas_threads`: The BLAS thread cap for the length of the call, restored on the way out.
  - `progress`: Per-wavelength callback under the contract in `Solver`.

#### `integral` (defined in `gratinglab.solvers.integral`)

`integral = register(IntegralSolver())`

#### `RcwaSolver` (defined in `gratinglab.solvers.rcwa`)

`class RcwaSolver`

Fourier modal method with Li's rules and an S-matrix, in any mount.

Methods and properties:

- `solve(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, truncation: int=20, slices: int | None=None, workers: int=1, blas_threads: int | None=1, progress: 'Progress | None'=None) -> EfficiencyScan`: Efficiency over a wavelength scan at fixed geometry.
  - `truncation`: `M`: harmonics `-M..M` are kept.
  - `slices`: Slabs in the staircase of a non-lamellar profile.
  - `workers`: Threads solving wavelengths concurrently.
  - `blas_threads`: The BLAS thread cap for the length of the call, restored on the way out.
  - `progress`: Per-wavelength callback under the contract in `Solver`.

#### `rcwa` (defined in `gratinglab.solvers.rcwa`)

`rcwa = register(RcwaSolver())`

#### `interference_factor` (defined in `gratinglab.geometry`)

`interference_factor(s: ArrayLike, n_grooves: int) -> NDArray[np.float64]`

The finite-N grating interference function, ISSI eq. (8).

#### `scalar` (defined in `gratinglab.solvers.scalar`)

`scalar = register(ScalarSolver())`

### `gratinglab.compare`

Run one problem through several methods and line the answers up.

#### `sweep`

`sweep(problem: Problem, illumination: Illumination, wavelengths: ArrayLike, methods: Sequence[Method], options: dict[str, dict[str, Any]] | None=None, *, progress: 'Progress | None'=None) -> list[EfficiencyScan]`

Solve `problem` with each method on a common wavelength grid.

Parameters:

- `methods`: Registered solver names (`"scalar"`), or `EfficiencyScan` objects for precomputed data such as an imported PCGrate table.
- `options`: Per-method keyword arguments, keyed by method name, e.g.
- `progress`: Called `(done, total)` over the whole sweep instead of per method, so a bar driven by it never restarts at a method boundary.

#### `align`

`align(scans: Iterable[Participant]) -> Comparison`

Put several scans, and any measurements, on a shared order set.

#### `Comparison`

`class Comparison`

Several methods on one wavelength grid and one order set, with any measurements beside them.

Fields:

- `wavelengths: NDArray[np.float64]`
- `orders: NDArray[np.int64]`
- `methods: tuple[str, ...]`
- `efficiency: NDArray[np.float64]`
- `scans: tuple[EfficiencyScan, ...]`
- `measurements: tuple[str, ...] = ()`
- `measured: tuple[MeasuredEfficiency, ...] = ()`

Methods and properties:

- `measured_order(m: int) -> dict[str, OrderPoints]`: Measured points in order `m`, with error bars, per measurement.
- `residuals(measurement: str, method: str) -> Residuals`: The named method evaluated at every point of the named measurement.
- `order(m: int) -> dict[str, NDArray[np.float64]]`: Efficiency in order `m` versus wavelength, per method.
- `difference(a: str, b: str) -> NDArray[np.float64]`: Signed `a - b` over the full grid.
- `max_abs_difference(a: str, b: str) -> float`
- `summary(a: str, b: str) -> dict[str, float]`: Where and how much two methods disagree.

#### `Residuals`

`class Residuals`

Measured minus modelled efficiency at every measured point.

Fields:

- `measurement: str`
- `method: str`
- `order: NDArray[np.int64]`
- `wavelength: NDArray[np.float64]`
- `measured: NDArray[np.float64]`
- `sigma: NDArray[np.float64]`
- `model: NDArray[np.float64]`
- `propagating: NDArray[np.bool_]`

Methods and properties:

- `residual` (property)
- `pull` (property)
- `summary() -> dict[str, float]`: How far the model is from the data, and where it is furthest.
- `evanescent_warning() -> str | None`: Say which measured points the model cannot propagate, or None.

#### `records`

`records(scans: Iterable[Participant]) -> list[dict[str, Any]]`

Tidy long-form rows across several scans, ready for a DataFrame.

### `gratinglab.convergence`

Demonstrate convergence, or decline to claim it.

#### `ConvergenceReport`

`class ConvergenceReport`

What a sweep found, including when it found nothing.

Fields:

- `knob: str`
- `values: tuple[int, ...]`
- `differences: tuple[float, ...]`
- `tolerance: float`
- `plateau: int`
- `converged_at: int | None`
- `scan: EfficiencyScan`
- `skipped: tuple[tuple[int, str], ...] = ()`

Methods and properties:

- `passed` (property): True only if a plateau was found.
- `final_difference` (property): The last change measured, which is the tightest bound the sweep supports.
- `as_notes() -> dict[str, object]`: The evidence, in a form that survives in `Provenance.notes`.

#### `DEFAULT_PLATEAU`

`DEFAULT_PLATEAU = 2`

#### `DEFAULT_TOLERANCE`

`DEFAULT_TOLERANCE = 1e-06`

#### `check_convergence`

`check_convergence(solver, problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, values: 'tuple[int, ...] | None'=None, tolerance: float=DEFAULT_TOLERANCE, plateau: int=DEFAULT_PLATEAU, progress: 'Progress | None'=None, **options) -> ConvergenceReport`

Sweep a solver's accuracy knob until the answer stops moving.

Parameters:

- `values`: Explicit ladder, ascending.
- `tolerance`: Largest efficiency change treated as "stopped moving".
- `plateau`: Consecutive differences that must fall below `tolerance`.
- `progress`: Called `(rungs_done, len(ladder))`.
- `**options`: Passed to every solve, so a sweep runs at the same settings as the production run it is certifying.

#### `doubling_ladder`

`doubling_ladder(start: int, rungs: int) -> tuple[int, ...]`

`rungs` values: `start`, `2*start`, `4*start`, and so on.

### `gratinglab.checks`

Physics self-checks that validate the model as well as the arithmetic.

#### `ReciprocityReport`

`class ReciprocityReport`

Outcome of a reciprocity check.

Fields:

- `max_violation: float`
- `worst_order: int | None`
- `worst_wavelength: float | None`
- `pairs_tested: int`
- `tolerance: float`

Methods and properties:

- `passed` (property)

#### `EnergyReport`

`class EnergyReport`

Outcome of an energy-balance check.

Fields:

- `total: NDArray[np.float64]`
- `wavelengths: NDArray[np.float64]`
- `tolerance: float`
- `lossless: bool`

Methods and properties:

- `max_excess` (property): How far above unity the summed efficiency ever goes.
- `max_deficit` (property): How far below unity.
- `unphysical` (property): Wavelengths where efficiency exceeds unity beyond tolerance.
- `passed` (property)

#### `check_reciprocity`

`check_reciprocity(solver, problem: Problem, illumination: Illumination, wavelengths: ArrayLike, *, tolerance: float=1e-09, max_orders: int | None=12, **options) -> ReciprocityReport`

Verify Lorentz reciprocity for a solver.

Parameters:

- `max_orders`: Cap on how many orders to test per wavelength, since each one costs an extra solve.

#### `check_energy_balance`

`check_energy_balance(scan: EfficiencyScan, *, tolerance: float=1e-06, lossless: bool=False) -> EnergyReport`

Verify that summed efficiency is physically admissible.

Parameters:

- `lossless`: Require `sum == 1` exactly (within tolerance).

### `gratinglab.resolution`

Resolving power and the finite-N line profile.

#### `ResolvingPower`

`class ResolvingPower`

The resolving power of one order at one wavelength.

Fields:

- `order: int`
- `wavelength: float`
- `n_grooves: int`
- `r: float`
- `delta_lambda: float`
- `criterion: str = 'rayleigh'`

#### `resolving_power`

`resolving_power(problem: Problem, illumination: Illumination, wavelength: float, order: int) -> ResolvingPower`

Rayleigh resolving power R = |m|N of one propagating order.

#### `line_profile`

`line_profile(problem: Problem, illumination: Illumination, wavelength: float, order: int, *, n_points: int=1001, half_widths: float=3.0) -> tuple[NDArray[np.float64], NDArray[np.float64]]`

The angular line shape of one order: `(beta_deg, intensity)`.

#### `describe`

`describe(problem: Problem, illumination: Illumination, wavelength: float, orders: NDArray[np.int64] | list[int]) -> str`

One human-readable line per order with a defined resolving power.

### `gratinglab.geometry`

Core grating geometry: the generalized grating equation and order bookkeeping.

#### `sin_beta`

`sin_beta(order: ArrayLike, wavelength: float, period: float, sin_alpha: float, sin_gamma: float=1.0) -> NDArray[np.float64]`

Return \sin\beta_m from the generalized grating equation.

Parameters:

- `order`: Diffraction order index m.
- `wavelength, period`: Both in nm (any consistent unit works, since only the ratio enters).
- `sin_alpha`: Sine of the azimuthal incidence angle.
- `sin_gamma`: Sine of the half-cone angle.

#### `beta`

`beta(sin_beta_m: ArrayLike, transmitted: bool=False) -> NDArray[np.float64]`

Return \beta_m in radians, on the correct branch.

#### `cos_beta`

`cos_beta(sin_beta_m: ArrayLike, transmitted: bool=False) -> NDArray[np.float64]`

Return \cos\beta_m, signed by branch.

#### `order_range`

`order_range(wavelength: float, period: float, sin_alpha: float, sin_gamma: float=1.0) -> NDArray[np.int64]`

Return every propagating order index, ascending.

#### `is_propagating`

`is_propagating(sin_beta_m: ArrayLike) -> NDArray[np.bool_]`

True where an order propagates, i.e. |\sin\beta_m| \le 1.

#### `flux_obliquity`

`flux_obliquity(cos_alpha: ArrayLike, cos_beta_m: ArrayLike) -> NDArray[np.float64]`

Flux projection factor for a diffracted order.

#### `facet_graze`

`facet_graze(gamma: float, blaze_angle: float, alpha: float) -> float`

Graze angle onto a sawtooth groove facet, in radians.

#### `sin_facet_graze`

`sin_facet_graze(gamma: float, tilt: ArrayLike, angle: ArrayLike) -> NDArray[np.float64]`

"\sin\zeta = \sin\gamma\,\cos(\text{tilt} - \text{angle}), unclipped.

#### `horizon_clearance`

`horizon_clearance(height_nm: ArrayLike, period: float, angle: float) -> NDArray[np.float64]`

Signed height (nm) of each point above the ray horizon at `angle`.

#### `horizon_visible`

`horizon_visible(height_nm: ArrayLike, period: float, angle: float) -> NDArray[np.bool_]`

Which points on the groove a ray at `angle` can reach.

Parameters:

- `height_nm`: Groove height in nm on a uniform grid over one period, `t = arange(n)/n`.
- `period`: Groove period in nm, in the same unit as `height_nm`, because the ray's run-to-drop ratio compares the two directly.
- `angle`: Transverse azimuth of the ray in radians, from the grating normal.

#### `horizon_weights`

`horizon_weights(height_nm: ArrayLike, period: float, angle: float) -> NDArray[np.float64]`

Quadrature weights for the lit region, with sub-cell shadow boundaries.

#### `blaze_direction`

`blaze_direction(blaze_angle: float, alpha: float) -> float`

Azimuthal direction of peak blaze response, \beta_b = 2\delta - \alpha.

#### `blaze_wavelength`

`blaze_wavelength(order: ArrayLike, period: float, blaze_angle: float, alpha: float, gamma: float) -> NDArray[np.float64]`

Blaze wavelength for the given order(s), in the units of `period`.

#### `littrow_alpha`

`littrow_alpha(order: int, wavelength: float, period: float, gamma: float) -> float`

Azimuthal incidence angle that sends order `order` back along itself, in radians.

#### `interference_factor`

`interference_factor(s: ArrayLike, n_grooves: int) -> NDArray[np.float64]`

The finite-N grating interference function, ISSI eq. (8).

## Materials and coatings

### `gratinglab.materials`

Optical constants: looking them up, and reading your own.

#### `HC_EV_NM` (defined in `gratinglab.materials.optical`)

`HC_EV_NM = 1239.84193`

#### `LIBRARY_ENV`

`LIBRARY_ENV = 'GRATINGLAB_MATERIALS'`

#### `OpticalConstants` (defined in `gratinglab.materials.optical`)

`class OpticalConstants`

A tabulated index, and a record of where it came from.

Fields:

- `name: str`
- `wavelength_nm: NDArray[np.float64]`
- `decrement: NDArray[np.float64]`
- `absorption: NDArray[np.float64]`
- `source: str = 'unknown'`

Methods and properties:

- `range_nm` (property)
- `covers(wavelength_nm: ArrayLike) -> NDArray[np.bool_]`: Which of these wavelengths the table can answer for.
- `n(wavelength_nm: ArrayLike) -> NDArray[np.complex128]`: Complex index 1 - \text{decrement} + i\,\text{absorption}.
- `at(wavelength_nm: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]`: `(decrement, absorption)`, linearly interpolated.
- `critical_angle(wavelength_nm: ArrayLike) -> NDArray[np.float64]`: Total-external-reflection critical graze angle, radians.
- `near_unity(wavelength_nm: ArrayLike) -> NDArray[np.bool_]`: Where |n - 1| \le `NEAR_UNITY`: the X-ray-like regime.
- `caveats(wavelength_nm: ArrayLike) -> tuple[str, ...]`: Provenance warnings this material asks for at these wavelengths.

#### `ScatteringFactors` (defined in `gratinglab.materials.factors`)

`class ScatteringFactors`

One element's f_1, f_2 against ascending energy in eV.

Fields:

- `symbol: str`
- `energy_ev: NDArray[np.float64]`
- `f1: NDArray[np.float64]`
- `f2: NDArray[np.float64]`
- `source: str`

#### `TypicalConstants` (defined in `gratinglab.materials.typical`)

`class TypicalConstants(OpticalConstants)`

An `OpticalConstants` evaluated from the model, not interpolated.

Fields:

- `formula: str = ''`
- `density: float = 0.0`
- `composition: tuple = field(default=(), repr=False)`

Methods and properties:

- `at(wavelength_nm)`
- `edges() -> tuple[tuple[str, float], ...]`: Every core level in the material, as `("Au M5", eV)`, by energy.
- `caveats(wavelength_nm) -> tuple[str, ...]`: Where these wavelengths reach the model's qualitative bands.

#### `UnknownMaterial`

`class UnknownMaterial(KeyError)`

A material name with no table behind it.

#### `available`

`available() -> tuple[str, ...]`

Material names across every library, sorted.

#### `cc0` (defined in `gratinglab.materials.cc0`)

The submodule `gratinglab.materials.cc0`, listed below where it is part of this page.

#### `data_dir`

`data_dir() -> Path`

Where bundled tables are read from. Exposed so a test can say that the directory being empty is a supported state rather than a broken install.

#### `epics` (defined in `gratinglab.materials.epics`)

The submodule `gratinglab.materials.epics`, listed below where it is part of this page.

#### `factor_elements`

`factor_elements() -> tuple[str, ...]`

The elements with a `<Symbol>.nff` in a library, by atomic number: what a `factors:` formula may be made of on this machine.

#### `factors`

`factors(formula: str, density: float | None=None) -> OpticalConstants`

`formula` at `density` g/cm^3 from the `<Symbol>.nff` files in your libraries; see `.factors`. `density` defaults as `typical`'s does, and is required for anything else.

#### `from_ari_file`

`from_ari_file(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a PCGrate `.ari` table.

#### `from_cxro_file`

`from_cxro_file(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a CXRO/Henke `(energy, delta, beta)` export you downloaded.

#### `from_nk_file`

`from_nk_file(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a plain `wavelength, n[, k]` table, such as an ellipsometry export; the header must name the first column's unit. See `.nk`.

#### `from_refractiveindex_file`

`from_refractiveindex_file(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a refractiveindex.info YAML file, ultraviolet to infrared.

#### `install`

`install(path: 'str | Path', name: str | None=None, *, overwrite: bool=False) -> Path`

Copy a table into your library, after proving that it reads.

#### `library_dirs`

`library_dirs() -> tuple[Path, ...]`

Every directory searched for a material, in the order searched.

#### `lookup`

`lookup(name: str) -> OpticalConstants`

A material by name, e.g. `"Au"`, from the first library that has it.

#### `read_ari` (defined in `gratinglab.materials.optical`)

`read_ari(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a PCGrate `.ari` table.

#### `read_cxro` (defined in `gratinglab.materials.optical`)

`read_cxro(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a CXRO/Henke `(energy, delta, beta)` export.

#### `read_nff` (defined in `gratinglab.materials.factors`)

`read_nff(path: 'str | Path', symbol: str | None=None) -> ScatteringFactors`

Read an `E(eV) f1 f2` table; `symbol` defaults to the file stem.

#### `read_nk` (defined in `gratinglab.materials.nk`)

`read_nk(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read a `wavelength, n[, k]` table; `name` defaults to the file stem.

#### `read_refractiveindex` (defined in `gratinglab.materials.refractiveindex`)

`read_refractiveindex(path: 'str | Path', name: str | None=None) -> OpticalConstants`

Read one refractiveindex.info YAML file.

#### `typical` (defined in `gratinglab.materials.typical`)

`typical(formula: str, density: float | None=None) -> TypicalConstants`

The model for `formula` (`"Au"`, `"SiO2"`) at `density` g/cm^3.

#### `user_dir`

`user_dir() -> Path`

Your default library, used when `GRATINGLAB_MATERIALS` is unset.

#### `write_ari` (defined in `gratinglab.materials.optical`)

`write_ari(constants: OpticalConstants, path: 'str | Path') -> Path`

Write a `.ari` PCGrate can consume.

### `gratinglab.materials.cc0`

The bundled CC0 tables: ultraviolet-to-infrared coatings, by `cc0:` name.

#### `PREFIX`

`PREFIX = 'cc0:'`

#### `available`

`available() -> tuple[str, ...]`

Every bundled table as a coating name, `cc0:<Name>`, sorted.

#### `data_dir`

`data_dir() -> Path`

Where the bundled CC0 tables are.

#### `load`

`load(name: str) -> OpticalConstants`

A bundled table by name, `"cc0:Au"` or `"Au"`; `KeyError` if there is none. Its `name` is always the prefixed form.

#### `metadata`

`metadata(name: str) -> dict`

The `.json` beside a table: dataset, paper, licence, range, resampling. `name` may be `"Au"` or `"cc0:Au"`.

#### `nk`

`nk(name: str, wavelength_nm: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]`

`(n, k)` of a bundled table at these wavelengths, in nm, linearly interpolated. Outside the table's range it raises, as every table does.

### `gratinglab.materials.epics`

Bundled X-ray scattering factors from LLNL's EPICS2025, by `epics:` name.

#### `PREFIX`

`PREFIX = 'epics:'`

#### `available`

`available() -> tuple[str, ...]`

The elements bundled, as symbols; a formula may use any of them.

#### `data_dir`

`data_dir() -> Path`

Where the bundled EPICS scattering factors are.

#### `load`

`load(formula: str, density: float, name: str) -> OpticalConstants`

`formula` at `density` g/cm^3 from the bundled factors.

#### `metadata`

`metadata() -> dict`

Source, licence, attribution, the changes made, and the elements.

#### `scattering_factors`

`scattering_factors(symbol: str) -> ScatteringFactors`

One element's bundled f_1, f_2; `KeyError` if not bundled.

### `gratinglab.materials.typical`

A typical material's X-ray index, from physical facts instead of a table.

#### `ELEMENTS`

`ELEMENTS = ...`

#### `DENSITIES`

`DENSITIES = ...`

#### `TypicalConstants`

`class TypicalConstants(OpticalConstants)`

An `OpticalConstants` evaluated from the model, not interpolated.

Fields:

- `formula: str = ''`
- `density: float = 0.0`
- `composition: tuple = field(default=(), repr=False)`

Methods and properties:

- `at(wavelength_nm)`
- `edges() -> tuple[tuple[str, float], ...]`: Every core level in the material, as `("Au M5", eV)`, by energy.
- `caveats(wavelength_nm) -> tuple[str, ...]`: Where these wavelengths reach the model's qualitative bands.

#### `typical`

`typical(formula: str, density: float | None=None) -> TypicalConstants`

The model for `formula` (`"Au"`, `"SiO2"`) at `density` g/cm^3.

#### `from_name`

`from_name(name: str) -> TypicalConstants`

A `coating` string, `typical:<formula>[@<density>]`, as a model.

#### `PREFIX`

`PREFIX = 'typical:'`

### `gratinglab.materials.factors`

A material's X-ray index from tabulated atomic scattering factors.

#### `PREFIX`

`PREFIX = 'factors:'`

#### `SUFFIX`

`SUFFIX = '.nff'`

#### `ScatteringFactors`

`class ScatteringFactors`

One element's f_1, f_2 against ascending energy in eV.

Fields:

- `symbol: str`
- `energy_ev: NDArray[np.float64]`
- `f1: NDArray[np.float64]`
- `f2: NDArray[np.float64]`
- `source: str`

#### `read_nff`

`read_nff(path: 'str | Path', symbol: str | None=None) -> ScatteringFactors`

Read an `E(eV) f1 f2` table; `symbol` defaults to the file stem.

#### `parse_formula`

`parse_formula(formula: str) -> tuple[tuple[str, float], ...]`

`"SiO2"` as `(("Si", 1.0), ("O", 2.0))`; counts may be fractional.

#### `index`

`index(f1: ArrayLike, f2: ArrayLike, mass: float, density: float, wavelength_nm: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]`

`(decrement, absorption)` from f_1, f_2 summed over one formula unit of molar mass `mass` g/mol, at `density` g/cm^3.

#### `factors`

`factors(formula: str, density: float, tables: Mapping[str, ScatteringFactors], name: str | None=None) -> OpticalConstants`

The index of `formula` at `density` g/cm^3 from per-element `tables`.

### `gratinglab.mirror`

A flat mirror: a coating stack's reflectivity, and how deep the light goes.

#### `Mirror`

`class Mirror`

A flat `substrate` under `layers` (innermost first), under vacuum.

Fields:

- `substrate: str`
- `layers: tuple[ConformalLayer, ...] = ()`
- `roughness: float = 0.0`

Methods and properties:

- `amplitude(graze_deg: ArrayLike, wavelength_nm: ArrayLike)`: `(r_s, r_p)`, broadcast over `graze_deg` and `wavelength_nm`.
- `reflectivity(graze_deg: ArrayLike, wavelength_nm: ArrayLike, polarization: Polarization='unpolarized') -> NDArray[np.float64]`: Specular reflectivity, in [0, 1].
- `penetration_depth(graze_deg: ArrayLike, wavelength_nm: ArrayLike) -> dict[str, NDArray[np.float64]]`: 1/e intensity depth in nm in each material, each taken as bulk, from the surface material down to the substrate.
- `bulk_thickness(graze_deg: float, wavelength_nm: float, tolerance: float=0.001, polarization: Polarization='unpolarized') -> float`: Thinnest outermost layer, in nm, beyond which the reflectivity stays within `tolerance` (relative) of that layer as bulk, with the rest of the stack beneath it.

#### `stack_amplitude`

`stack_amplitude(indices: 'list[ArrayLike]', thicknesses: 'list[float]', graze_rad: ArrayLike, wavelength_nm: ArrayLike, roughness_nm: float=0.0) -> tuple[NDArray[np.complex128], NDArray[np.complex128]]`

`(r_s, r_p)` of a stack under vacuum.

#### `Polarization`

`Polarization = Literal['s', 'p', 'unpolarized']`

## Measurements and files

### `gratinglab.measured`

Measured diffraction efficiency, with an uncertainty on every point.

#### `MeasurementProvenance`

`class MeasurementProvenance`

Where a measurement was taken, and under what conditions.

Fields:

- `label: str = 'measured'`
- `facility: str | None = None`
- `campaign: str | None = None`
- `polarization: str | None = None`
- `geometry: Mapping[str, float] = field(default_factory=dict)`
- `source: str | None = None`
- `notes: dict[str, Any] = field(default_factory=dict)`

Methods and properties:

- `method` (property): The comparison label, under the name a scan's provenance uses.

#### `MeasuredEfficiency`

`class MeasuredEfficiency`

Absolute efficiency measured per order, sparse, with a σ per point.

Fields:

- `order: NDArray[np.int64]`
- `wavelength: NDArray[np.float64]`
- `value: NDArray[np.float64]`
- `sigma: NDArray[np.float64]`
- `provenance: MeasurementProvenance = field(default_factory=MeasurementProvenance)`

Methods and properties:

- `from_energies(order: ArrayLike, energy_ev: ArrayLike, value: ArrayLike, sigma: ArrayLike, provenance: MeasurementProvenance | None=None) -> 'MeasuredEfficiency'` (classmethod): Build from photon energies in eV, as beamline data is labelled.
- `method` (property): The comparison label, from the provenance.
- `orders` (property): The orders with at least one measured point, ascending.
- `energy_ev` (property): Photon energy of each point in eV, parallel to `wavelength`.
- `points(m: int) -> OrderPoints`: The measured points of order `m`.
- `wavelength_grid() -> NDArray[np.float64]`: Every distinct measured wavelength, ascending.
- `illumination(polarization: str | None=None) -> Illumination`: The `Illumination` this was measured in.
- `to_records() -> list[dict[str, Any]]`: Tidy long-form records, one per measured point.

#### `OrderPoints`

`class OrderPoints`

The measured points of one order, ascending in wavelength.

Fields:

- `order: int`
- `wavelengths: NDArray[np.float64]`
- `value: NDArray[np.float64]`
- `sigma: NDArray[np.float64]`

### `gratinglab.io.boundary`

Saving a measured groove profile with its scale and where it came from.

#### `FORMAT`

`FORMAT = 'gratinglab-boundary'`

#### `VERSION`

`VERSION = 1`

#### `BoundaryFile`

`class BoundaryFile`

A groove profile read back from a gratinglab `.json`.

Fields:

- `period_nm: float`
- `t: tuple[float, ...]`
- `y: tuple[float, ...]`
- `n_grooves: int | None = None`
- `blaze_angle: float | None = None`
- `metrics: dict = field(default_factory=dict)`
- `provenance: dict = field(default_factory=dict)`

Methods and properties:

- `profile()`: The shape, as the solvers take it.
- `to_problem(*, coating=None, substrate=None, roughness=0.0)`: This groove as an efficiency problem, with the period it was measured at.

#### `read_boundary_json`

`read_boundary_json(path: 'str | Path') -> BoundaryFile`

Read a gratinglab `.json` boundary profile.

#### `read_profile_file`

`read_profile_file(path: 'str | Path')`

A profile from either a gratinglab `.json` or a PCGrate `.ggp`.

#### `write_boundary_csv`

`write_boundary_csv(path: 'str | Path', profile: Any, *, source: 'str | Path | None'=None, settings: Any=None) -> Path`

Write `profile` as a CSV table under `#` comment lines.

#### `write_boundary_json`

`write_boundary_json(path: 'str | Path', profile: Any, *, source: 'str | Path | None'=None, settings: Any=None, blaze_angle: float | None=None) -> Path`

Write `profile` (a `BoundaryProfile`) as a gratinglab `.json`.

### `gratinglab.io.ggp`

Reader and writer for PCGrate `.ggp` boundary profiles.

#### `GgpFile`

`class GgpFile`

A parsed `.ggp`, with the control-string provenance kept.

Fields:

- `t: np.ndarray`
- `y: np.ndarray`
- `header_variant: str`
- `format_valid: bool`
- `source: Path`
- `profile_type: str = 'polygonal'`
- `type_code: tuple[int, int] | None = None`
- `parameters: Mapping[str, float] = field(default_factory=dict)`
- `harmonics: Mapping[str, Mapping[int, float]] = field(default_factory=dict)`
- `period: float | None = None`
- `psc: float = 1.0`

Methods and properties:

- `depth` (property): Peak-to-valley height, in units of the period.

#### `GGP_HEADER`

`GGP_HEADER = '3 0 - Polygonal type\nPeriod: 1 PSC: 1'`

#### `MAX_HARMONIC`

`MAX_HARMONIC = 5000`

#### `MAX_HARMONIC_AMPLITUDE`

`MAX_HARMONIC_AMPLITUDE = 50.0`

#### `PROFILE_TYPES`

`PROFILE_TYPES = ...`

#### `read_ggp`

`read_ggp(path: str | Path, *, samples: int=DEFAULT_SAMPLES) -> GgpFile`

Parse a `.ggp` of any of PCGrate's border profile types.

#### `read_profile`

`read_profile(path: str | Path) -> FromProfileData`

Read a `.ggp` straight into a profile.

#### `write_ggp`

`write_ggp(path: str | Path, profile: FromProfileData | None=None, *, t: ArrayLike | None=None, y: ArrayLike | None=None, fmt: str='%f', header: bool=True) -> Path`

Write a profile as `x y` points for PCGrate.

#### `to_profile`

`to_profile(ggp: GgpFile) -> FromProfileData`

Convert to a `FromProfileData`.

### `gratinglab.io.efficiency_table`

Reader for efficiency tables exported by external grating codes.

#### `EfficiencyTable`

`class EfficiencyTable`

A parsed PCGrate export, before conversion to an `EfficiencyScan`.

Fields:

- `problem_name: str`
- `version: str`
- `solved_at: str`
- `calculating_time: str`
- `scan_variables: tuple[str, ...]`
- `scan_units: tuple[str, ...]`
- `scan_values: np.ndarray`
- `orders: np.ndarray`
- `polarization: str`
- `reflected: bool`
- `efficiency: np.ndarray`
- `propagating: np.ndarray`
- `source: Path`

Methods and properties:

- `is_wavelength_scan` (property): True for a single-variable scan over wavelength.
- `wavelengths` (property): The wavelength axis.

#### `read_table`

`read_table(path: str | Path, *, encoding: str='cp1252') -> EfficiencyTable`

Parse a PCGrate-SX exported efficiency table.

Parameters:

- `path`: Path to the exported `.txt`.
- `encoding`: PCGrate runs on Windows and writes cp1252.

#### `MISSING`

`MISSING = '--'`

#### `XmlEfficiencyTable`

`class XmlEfficiencyTable`

A parsed PCGrate XML results file, one entry per scan point.

Fields:

- `orders: tuple[np.ndarray, ...]`
- `efficiency: tuple[np.ndarray, ...]`
- `polarization: str`
- `source: Path`

#### `read_xml_table`

`read_xml_table(path: str | Path, *, polarization: str='unpolarized') -> XmlEfficiencyTable`

Parse a PCGrate XML results file for one polarization.

Parameters:

- `polarization`: `"TE"`, `"TM"` or `"unpolarized"`, which selects the `Efficiency_TE`, `Efficiency_TM` or `Efficiency` attribute.

#### `xml_to_scan`

`xml_to_scan(table: XmlEfficiencyTable, wavelengths, *, method: str='imported', version: str='PCGrate (XML)') -> EfficiencyScan`

Put a parsed XML table on a wavelength axis the caller supplies.

#### `read_xml_scan`

`read_xml_scan(path: str | Path, wavelengths, *, polarization: str='unpolarized', method: str='imported', version: str='PCGrate (XML)') -> EfficiencyScan`

Read a PCGrate XML results file straight into an `EfficiencyScan`.

### `gratinglab.io.txl`

Writer for Raith TEXTLIB / LETXTLIB (`.txl`) grating layouts.

#### `DIALECTS`

`DIALECTS = {'TEXTLIB': '9.0.0', 'LETXTLIB': '1.0.0'}`

#### `TxlError`

`class TxlError(ValueError)`

Raised when a layout cannot be written as valid TEXTLIB.

#### `groove_edges`

`groove_edges(period_nm: float | Callable[[float], float], across_nm: float, duty_cycle: float=0.5) -> list[tuple[float, float]]`

Where each groove starts and stops, across the dispersion direction.

#### `dumps`

`dumps(*, period_nm: float | Callable[[float], float], length_nm: float, across_nm: float, duty_cycle: float=0.5, grooves_along: str='x', origin: str='centre', layer: int=0, structure: str='grating', groove_structure: str='groove', title: str | None=None, compact: bool=False, resolve_um: float=1e-05, dialect: str='TEXTLIB') -> str`

A grating layout as TEXTLIB source.

#### `write`

`write(path: str | Path, **kwargs) -> Path`

Write `dumps` to `path`, creating parent directories.

## Groove metrology

### `gratinglab.metrology`

Groove metrology: the analysis of measured grating surfaces.

#### `require_matplotlib`

`require_matplotlib() -> None`

Raise something useful rather than a bare ImportError.

#### `MATPLOTLIB_MISSING_MESSAGE`

`MATPLOTLIB_MISSING_MESSAGE = ...`

#### `run_single_file_analysis` (defined in `gratinglab.metrology.workflows`)

`run_single_file_analysis()`

Analyze a single AFM file with full diagnostic plots

#### `run_multiple_file_analysis` (defined in `gratinglab.metrology.workflows`)

`run_multiple_file_analysis()`

Analyze multiple files matching a pattern

#### `run_comparison_analysis` (defined in `gratinglab.metrology.workflows`)

`run_comparison_analysis()`

Compare specific samples with optional temperature grouping

#### `analyze_single_file` (defined in `gratinglab.metrology.analyzer`)

`analyze_single_file(filename, show_plots=True, settings=None)`

Analyze a single AFM file and extract blaze angles

### `gratinglab.metrology.boundary`

Boundary profile generation for PCGrate

#### `BoundaryProfile` (defined in `gratinglab.metrology.boundary.pipeline`)

`class BoundaryProfile`

One averaged, normalised groove, and how it was arrived at.

Fields:

- `x_norm: np.ndarray`
- `y_norm: np.ndarray`
- `x_avg_um: np.ndarray`
- `y_avg_nm: np.ndarray`
- `y_std_nm: np.ndarray`
- `metrics: dict`
- `period_nm: float`
- `n_grooves: int`
- `n_used: int`
- `n_edge_rejected: int`
- `n_mask_rejected: int = 0`
- `profile_x_um: np.ndarray = field(repr=False, default=None)`
- `profile_y_nm: np.ndarray = field(repr=False, default=None)`
- `groove_centers: np.ndarray = field(repr=False, default=None)`

Methods and properties:

- `summary` (property): One-line description, for a status bar.
- `groove_residual_rms_nm` (property): RMS residual of the grooves about their average, in nm.
- `to_problem(*, coating=None, substrate=None, roughness=0.0, blaze_angle=None)`: This measured groove as an efficiency problem.

#### `build_boundary_profile` (defined in `gratinglab.metrology.boundary.pipeline`)

`build_boundary_profile(data, scan_x_size, settings, orientation=None) -> BoundaryProfile`

Average the grooves of one scan into a normalised boundary profile.

#### `SwathStatistics` (defined in `gratinglab.metrology.boundary.swaths`)

`class SwathStatistics`

The averaged groove of each swath, aligned, and how much they differ.

Fields:

- `t: np.ndarray`
- `whole: BoundaryProfile`
- `profiles: np.ndarray`
- `row_ranges: list`
- `shift_nm: np.ndarray`
- `per_swath: list`
- `skipped: list = field(default_factory=list)`

Methods and properties:

- `n_swaths` (property)
- `mean` (property)
- `std` (property): Pointwise spread across swaths, fractions of the period.
- `between_rms_nm` (property): Swath-to-swath shape spread, RMS over the period, nm.
- `within_rms_nm` (property): Groove-to-groove spread within a swath, RMS over the period, averaged over swaths, nm.
- `whole_vs_swaths_rms_nm` (property): How far the whole-scan groove sits from the swaths' mean, RMS, nm.
- `metric_summary() -> dict`: mean, std, min and max of each per-swath scalar.
- `summary() -> str`: A few lines for a panel or a log.
- `write_csv(path) -> Path`: One row per swath: rows, shift, counts and scalars, under # comment lines.

#### `swath_statistics` (defined in `gratinglab.metrology.boundary.swaths`)

`swath_statistics(data, scan_x_size, settings, n_swaths=None) -> SwathStatistics`

Build the averaged groove for each swath of `data` and compare them.

#### `CrossSection` (defined in `gratinglab.metrology.boundary.cross_section`)

`class CrossSection`

A groove boundary traced off a cleave edge, averaged and fitted.

Fields:

- `x_nm: NDArray[np.float64]`
- `height_nm: NDArray[np.float64]`
- `period_nm: float`
- `period_source: Literal['measured', 'given']`
- `measured_period_nm: float`
- `measured_period_err_nm: float`
- `groove_centres_nm: NDArray[np.float64]`
- `placement_rms_nm: float`
- `u: NDArray[np.float64]`
- `y: NDArray[np.float64]`
- `normal_err: NDArray[np.float64]`
- `fit: TrapezoidFit`
- `level: float`
- `vacuum_level: float`
- `material_level: float`
- `pixel_x_nm: float`
- `pixel_y_nm: float`
- `foreshortened: Foreshortened`
- `foreshortening: float`
- `image_x_along_dispersion: bool`

Methods and properties:

- `depth_nm` (property): Peak-to-valley depth of the averaged groove.
- `to_profile() -> FromProfileData`: The averaged groove in the package's conventions.
- `summary` (property)

#### `TrapezoidFit` (defined in `gratinglab.metrology.boundary.cross_section`)

`class TrapezoidFit`

A `Trapezoidal` fitted to a traced cross-section.

Fields:

- `profile: Trapezoidal`
- `period_nm: float`
- `depth_nm: float`
- `depth_nm_err: float`
- `ridge_top_width: float`
- `ridge_top_width_err: float`
- `ridge_base_width: float`
- `ridge_base_width_err: float`
- `sidewall_angle_deg: float`
- `sidewall_angle_deg_err: float`
- `corner_radius_nm: float`
- `corner_radius_nm_err: float`
- `rms_residual_nm: float`
- `mean_profile_rms_nm: float`
- `mean_profile_max_nm: float`
- `n_grooves: int`
- `n_points: int`
- `uncertainty: Literal['groove-to-groove', 'covariance']`
- `per_groove: dict[str, NDArray[np.float64]]`

Methods and properties:

- `trench_width_mouth` (property): Width of the trench at the crest, as a fraction of the period.
- `trench_width_floor` (property): Width of the trench where the walls meet the floor.
- `summary` (property)

#### `trace_cross_section` (defined in `gratinglab.metrology.boundary.cross_section`)

`trace_cross_section(image: SemImage | ArrayLike, *, pixel_size_nm: float | None=None, foreshortened: Foreshortened | None=None, foreshortening: float | None=None, region: tuple[int, int, int, int] | None=None, material_below: bool=True, period_nm: float | None=None, smoothing_px: float=0.5, level: float | None=None, level_fraction: float=0.5, image_x_along_dispersion: bool=True) -> CrossSection`

Trace the groove boundary along a cleave edge and fit a trapezoid to it.

Parameters:

- `image`: A `SemImage` from `read_sem`, or a 2-D array of detector levels, in which case `pixel_size_nm` is required.
- `pixel_size_nm`: Overrides the image's own pixel size.
- `foreshortened`: Which image axis a tilted stage compressed: `"vertical"` (heights), `"horizontal"` (along the grooves' period) or `"neither"`.
- `foreshortening`: Overrides `SemImage.foreshortening`, the `cos` of the stage tilt.
- `region`: `(row0, row1, col0, col1)` to crop to, as array slices.
- `material_below`: Whether the solid is below the cleave edge in the image.
- `period_nm`: A period known better than a few dozen grooves can give it, from diffraction for instance.
- `smoothing_px`: Gaussian smoothing before the edge is located, in pixels.
- `level, level_fraction`: The iso-level, in the image's detector units, or its place between the vacuum and material levels (0.5, halfway, by default).
- `image_x_along_dispersion`: Whether the image's columns advance along the dispersion direction.

#### `flatten_endpoints` (defined in `gratinglab.metrology.boundary.average`)

`flatten_endpoints(x, y)`

Flatten a curve so it starts and ends at zero.

#### `average_grooves` (defined in `gratinglab.metrology.boundary.average`)

`average_grooves(x, y, groove_centers, period_nm, margin=0.0, n_points=2000, min_half_width=10, require_full_period=True)`

Extract each groove symmetrically and average them onto a common axis.

#### `groove_residuals` (defined in `gratinglab.metrology.boundary.average`)

`groove_residuals(grooves, x_common, y_avg, n_passes=3, n_steps=6)`

How far each groove departs from the average, once registered to it.

#### `normalize_profile` (defined in `gratinglab.metrology.boundary.average`)

`normalize_profile(x_avg, y_avg, period_nm, apply_smoothing=True, smoothing_window=5)`

Turn an averaged groove into a period-normalised, seamlessly tiling profile.

#### `profile_metrics` (defined in `gratinglab.metrology.boundary.average`)

`profile_metrics(x_normalized, y_normalized, period_nm, n_grooves)`

Slope and curvature statistics of the normalised profile

#### `select_grooves` (defined in `gratinglab.metrology.boundary.average`)

`select_grooves(x, y, groove_centers, period_nm, margin=0.0, min_half_width=10, require_full_period=True)`

The grooves `average_grooves` averages, each centred on its own axis in µm.

## Housekeeping

### `gratinglab.updates`

A "new version available" line for scripts and notebooks, once per release.

#### `PYPI_JSON`

`PYPI_JSON = 'https://pypi.org/pypi/gratinglab/json'`

#### `OFF_VARIABLE`

`OFF_VARIABLE = 'GRATINGLAB_NO_UPDATE_CHECK'`

#### `disable`

`disable() -> None`

Turn the notice and its request off for the rest of this process.

#### `enabled`

`enabled(env: Mapping[str, str] | None=None) -> bool`

False when the off variable says so, or when running under CI.

#### `fetch_latest`

`fetch_latest(timeout: float=TIMEOUT_S) -> str`

The newest version PyPI lists. Raises on any network or format fault.

#### `notice`

`notice(state: Mapping, installed: str) -> str | None`

The text to print, or None: only for a newer release not yet announced.

#### `notify`

`notify() -> None`

Print a waiting notice and refresh the answer, once per process.

#### `parse_version`

`parse_version(text: str) -> tuple[int, ...] | None`

The numeric release of a version string, `"0.5.4"` to `(0, 5, 4)`.

#### `state_path`

`state_path() -> Path`

`~/.gratinglab/update-check.json`, beside the materials library.
