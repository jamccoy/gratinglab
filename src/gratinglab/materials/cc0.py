r"""The bundled CC0 tables: ultraviolet-to-infrared coatings, by ``cc0:`` name.

```python
from gratinglab import materials

materials.cc0.available()             # ('cc0:Ag', 'cc0:Al', 'cc0:Au', ...)
gold = materials.lookup("cc0:Au")     # an OpticalConstants, like any table
n, k = materials.cc0.nk("Au", 633.0)  # interpolated, wavelength in nm
materials.cc0.metadata("Au")["reference"]
```

Seven tables from the refractiveindex.info database, which is dedicated to the
public domain under CC0 1.0: Al (Rakić 1995), Au (Olmon 2012, evaporated),
Ag (Yang 2015), Pt (Tselin 2024), MgF2 and SiO2 films (Franta) and fused
silica (Franta's plate). Each is ``cc0_data/<Name>.csv`` (wavelength in µm,
n, k) beside ``<Name>.json``, which names the dataset, the paper, the database
commit, the range and how the table was resampled. ``tools/cc0_tables.py``
writes both; ``docs/cc0-materials.md`` has the list and where the sources
disagree.

They sit under their own prefix, and not in the plain-name libraries, so
that ``coating="Au"`` still means a table of your own and still refuses when
there is none. A result made with ``cc0:Au`` says so in its name and its
``source``. :func:`gratinglab.materials.available` lists your libraries only;
:func:`available` here lists these.

The CSV is read by :func:`~.nk.read_nk`, so it is the same format a user's
``.csv`` is, and interpolation is :meth:`~.optical.OpticalConstants.at`'s:
linear, and refused outside the table's range. Called by
:func:`gratinglab.materials.lookup` for any name beginning ``cc0:``.
"""

from __future__ import annotations

import json
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .nk import read_nk
from .optical import OpticalConstants

__all__ = ["PREFIX", "available", "data_dir", "load", "metadata", "nk"]

PREFIX = "cc0:"

_DIR = Path(__file__).parent / "cc0_data"


def data_dir() -> Path:
    """Where the bundled CC0 tables are."""
    return _DIR


def _bare(name: str) -> str:
    return name[len(PREFIX):] if name.startswith(PREFIX) else name


def available() -> tuple[str, ...]:
    """Every bundled table as a coating name, ``cc0:<Name>``, sorted."""
    return tuple(sorted(f"{PREFIX}{p.stem}" for p in _DIR.glob("*.csv")))


def _path(name: str, suffix: str) -> Path:
    bare = _bare(name)
    path = _DIR / f"{bare}{suffix}"
    if not bare or not path.is_file():
        raise KeyError(
            f"no bundled CC0 table {PREFIX}{bare}; there are "
            f"{', '.join(available())}"
        )
    return path


def metadata(name: str) -> dict:
    """The ``.json`` beside a table: dataset, paper, licence, range, resampling.
    ``name`` may be ``"Au"`` or ``"cc0:Au"``."""
    return json.loads(_path(name, ".json").read_text(encoding="utf-8"))


def load(name: str) -> OpticalConstants:
    """A bundled table by name, ``"cc0:Au"`` or ``"Au"``; ``KeyError`` if
    there is none. Its ``name`` is always the prefixed form."""
    bare = _bare(name)
    path = _path(bare, ".csv")
    return _read(bare, path.stat().st_mtime_ns)


@lru_cache(maxsize=None)
def _read(bare: str, mtime_ns: int) -> OpticalConstants:
    table = read_nk(_DIR / f"{bare}.csv", name=f"{PREFIX}{bare}")
    meta = metadata(bare)
    dataset = meta["source"]["dataset"].removeprefix("database/data/")
    doi = f", doi:{meta['doi'][0]}" if meta["doi"] else ""
    source = (
        f"bundled {PREFIX}{bare}: refractiveindex.info {dataset} "
        f"({meta['short_reference']}{doi}; CC0 1.0), "
        f"resampled to {meta['points']} points"
    )
    return replace(table, source=source)


def nk(name: str, wavelength_nm: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """``(n, k)`` of a bundled table at these wavelengths, in nm, linearly
    interpolated. Outside the table's range it raises, as every table does."""
    table = load(name)
    decrement, absorption = table.at(wavelength_nm)
    return 1.0 - decrement, absorption
