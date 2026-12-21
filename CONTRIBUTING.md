# Contributing to gratinglab

Thank you for taking the time. gratinglab is a small project, and a bug
report, a measured efficiency that disagrees with a solver, or a question about
a sign convention is as useful as code. This page says how to report a
problem, how to ask for help, and how to send a change.

## Reporting a problem

Open an issue on the
[issue tracker](https://github.com/jamccoy/gratinglab/issues). The template
asks for what makes a report actionable here:

- the gratinglab version (`python -c "import gratinglab; print(gratinglab.__version__)"`),
  Python version and operating system;
- the smallest script that shows the problem. **File, Copy as Python** in the
  efficiency window writes one for whatever is on screen;
- what you expected, what you got, and, for a wrong number, where the expected
  value comes from (a measurement, a published table, another code);
- the result's `provenance`, which records the solver, its settings and the
  optical constant table a run actually used.

A disagreement between a solver and a measurement or a published benchmark is
a welcome report even when you are not sure which side is wrong. The project
records such cases in [`docs/findings.md`](docs/findings.md), resolved or not.

Please do not attach research data you are not free to share. A synthetic
groove or a published profile that reproduces the problem is enough.

## Asking for help

Questions go on the issue tracker too: open an issue and say it is a question.
Before asking, these may already answer it:

- [`docs/python.md`](docs/python.md), the tour of the Python interface, and
  [`docs/api.md`](docs/api.md), the reference for every public name;
- [`examples/`](examples/README.md), runnable scripts the test suite runs;
- [`docs/conventions.md`](docs/conventions.md), which defines every angle, sign
  and order convention and is normative;
- the theory pages under [`docs/theory/`](docs/theory/), also under **Help** in
  every window.

The project is maintained alongside other work, so a reply can take a few days.
There is no service-level promise, and no private support channel.

## Sending a change

Changes come as pull requests against `master`. For anything larger than a
small fix, opening an issue first to agree on the approach saves work on both
sides.

### Setting up

```bash
git clone https://github.com/jamccoy/gratinglab.git
cd gratinglab
python -m venv .venv
.venv/bin/python -m pip install -e ".[dev,gui,metrology,refractiveindex]"
```

### Running the tests

```bash
.venv/bin/python -m pytest                 # everything, as CI runs it
.venv/bin/python -m pytest -m "not gui"    # skip the Qt windows
.venv/bin/python tools/test_fast.py        # the quick pass, BLAS capped
.venv/bin/ruff check .                     # the lint CI runs
```

CI runs the full suite on Linux (Python 3.11 and 3.12), macOS and Windows, and
a pull request is judged by that run. Tests that need the research group's AFM
scans or reference efficiency tables skip with a message naming the
environment variable that enables them, so a fresh clone passes.

### What a change needs

- **A test that fails without it.** For a fix, a test that reproduces the bug.
  For a numerical change, a check against something independent of the code:
  a closed form, a published value, energy balance or reciprocity, as
  [`docs/validation.md`](docs/validation.md) describes. A test that cannot fail
  is worse than none; [`docs/mutation-testing.md`](docs/mutation-testing.md)
  shows how to check.
- **An entry under "Unreleased" in [`CHANGELOG.md`](CHANGELOG.md)** for
  anything a user would notice. `tests/test_changelog.py` checks the layout.
- **Docstrings for any new public name.** [`docs/api.md`](docs/api.md) is built
  from them: run `python tools/api_reference.py` after changing a public
  signature or `__all__`, and `tests/test_api_reference.py` fails until you do.
- **The conventions in [`docs/conventions.md`](docs/conventions.md).** Lengths
  are nanometres and angles degrees at the interface. A solver takes the same
  `Problem` and `Illumination` as every other, and refuses with
  `UnsupportedConfiguration` what it cannot model rather than solving
  something nearby.

### What cannot be merged

- **Optical constant tables or other data that are not ours or in the public
  domain.** The rule and its one exception (the CC BY 4.0 EPICS2025 factors,
  shipped with their licence) are in
  [`SOURCES.md`](src/gratinglab/materials/data/SOURCES.md). A table under no
  stated licence, such as a CXRO export, cannot be committed, though a reader
  for its format can.
- **Measurement data** (AFM scans, efficiency campaigns) that the contributor
  is not free to publish.
- **A required dependency on a GUI toolkit or plotting stack.**
  `pip install gratinglab` stays numpy, scipy and pydantic (with endstation,
  which has no dependencies of its own); anything else goes behind an extra.

Contributions are accepted under the project's
[BSD 3-Clause licence](LICENSE): opening a pull request is taken as agreement
that the contribution may be distributed under it.

## Adding a solver

A solver is a class with `capabilities` and `solve(problem, illumination,
wavelengths, **settings)`, registered with `gratinglab.solvers.register` or
through the `gratinglab.solvers` entry point, so it can live in a
distribution of its own. Once registered it is listed by
`available_solvers()`, takes part in `sweep` and `align`, and gets a tab in the
efficiency window. `tests/test_solver_conformance.py` holds every registered
solver to the shared contract, and a new one should pass it before anything
else.
