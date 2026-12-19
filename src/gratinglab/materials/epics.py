r"""Bundled X-ray scattering factors from LLNL's EPICS2025, by ``epics:`` name.

```python
from gratinglab import materials

materials.epics.available()                    # ('Ag', 'Al', 'Au', 'B', ...)
gold = materials.lookup("epics:Au")            # Au at its default density
film = materials.lookup("epics:Au@18.5")       # at a density of your own
glass = materials.lookup("epics:SiO2@2.2")     # any formula of bundled elements
materials.epics.metadata()["attribution"]
```

Atomic scattering factors :math:`f_1, f_2` for 25 elements, 100 eV to 30 keV,
in ``epics_data/<Symbol>.nff``. A name resolves exactly as a ``factors:`` one
does (:mod:`.factors`): the independent-atom sum at a density, with the
default densities of :data:`.typical.DENSITIES` and ``@<g/cm^3>`` for any
other. The difference is where the files come from: these ship, so
``epics:SiO2@2.2`` is the same on every machine, and your own libraries are
not searched for them.

Where they come from, and the licence
=====================================

They are adapted from the EPICS2025 photon library (EPDL2025) of Lawrence
Livermore National Laboratory, which LLNL provides under the Creative Commons
Attribution 4.0 licence. That is not a public domain dedication: it lets the
data be shared and changed, commercially too, so long as LLNL is credited,
the licence is linked and the changes are stated. ``epics_data/LICENSE.md``
does that, ``metadata.json`` repeats it, and every table's ``source`` names
it. ``f2`` is computed from the library's photoionization cross sections and
``f1`` by Kramers-Kronig, not taken from its own anomalous scattering
factors, which read 5 to 33% high; ``tools/epics_tables.py`` explains.

Where not to use them
=====================

Independent atoms know nothing of chemistry, so within tens of eV of an
absorption edge (C K at 284 eV, O K at 543 eV, the Ni L edges near 855 eV,
the Au M edges) a measured table of the actual film is better. Below 100 eV
there are no values, because the library's authors advise against its
photoionization data there; between 100 and 250 eV they differ more from
other compilations than above. ``docs/epics-xray.md`` has the comparison.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

from . import factors as _factors
from .factors import ScatteringFactors, read_nff
from .optical import OpticalConstants

__all__ = ["PREFIX", "available", "data_dir", "load", "metadata", "scattering_factors"]

PREFIX = "epics:"

_DIR = Path(__file__).parent / "epics_data"


def data_dir() -> Path:
    """Where the bundled EPICS scattering factors are."""
    return _DIR


@lru_cache(maxsize=None)
def metadata() -> dict:
    """Source, licence, attribution, the changes made, and the elements."""
    return json.loads((_DIR / "metadata.json").read_text(encoding="utf-8"))


def available() -> tuple[str, ...]:
    """The elements bundled, as symbols; a formula may use any of them."""
    return tuple(sorted(metadata()["elements"]))


@lru_cache(maxsize=None)
def scattering_factors(symbol: str) -> ScatteringFactors:
    """One element's bundled :math:`f_1, f_2`; ``KeyError`` if not bundled."""
    if symbol not in metadata()["elements"]:
        raise KeyError(symbol)
    table = read_nff(_DIR / f"{symbol}.nff", symbol)
    return ScatteringFactors(
        table.symbol, table.energy_ev, table.f1, table.f2,
        f"{symbol}.nff (LLNL EPICS2025, CC BY 4.0, adapted)",
    )


def load(formula: str, density: float, name: str) -> OpticalConstants:
    """``formula`` at ``density`` g/cm^3 from the bundled factors.

    Raises ``KeyError`` naming any element that is not bundled.
    """
    missing = [s for s, _ in _factors.parse_formula(formula) if s not in metadata()["elements"]]
    if missing:
        raise KeyError(", ".join(missing))
    tables = {s: scattering_factors(s) for s, _ in _factors.parse_formula(formula)}
    table = _factors.factors(formula, density, tables, name=name)
    from dataclasses import replace

    return replace(
        table,
        source=(
            f"{table.source}. Scattering factors adapted from LLNL's EPICS2025 "
            "(EPDL2025), used under CC BY 4.0; see gratinglab/materials/epics_data/LICENSE.md"
        ),
    )
