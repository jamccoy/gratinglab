"""Build the bundled CC0 optical-constant tables from refractiveindex.info.

Writes ``src/gratinglab/materials/cc0_data/<Name>.csv`` (wavelength in um,
n, k) and ``<Name>.json`` (where it came from) for each entry of
:data:`MATERIALS`, which is the whole of what ``coating="cc0:<Name>"`` can
name. Run it from a checkout with the ``refractiveindex`` extra installed::

    git clone --depth 1 https://github.com/polyanskiy/refractiveindex.info-database
    python tools/cc0_tables.py path/to/refractiveindex.info-database

The source file is read with gratinglab's own reader, so a table here is
exactly what ``from_refractiveindex_file`` would give, clipped to
:data:`RANGE_UM`. It is then thinned: a source point is dropped when linear
interpolation across it, in n and k as :meth:`OpticalConstants.at` does,
keeps normal-incidence reflectance from vacuum within :data:`TOLERANCE` of
the source, and the complex index within :data:`INDEX_TOLERANCE` of it, at
every source point and every midpoint between them. The second guard is
what normal incidence cannot see: a glass's reflectance barely moves with n
(0.006 in n near 1.46 is 0.04 points), and a metal's infrared reflectance
hardly moves with n either, while a layer's phase or an oblique facet does.
Without it fused silica came out 0.006 high in n at 633 nm. The written CSV
is read back and checked against the full source before
anything is reported, so a rounding in the file cannot pass unseen. The
achieved error goes into each ``.json``; ``tests/test_cc0.py`` holds the
committed tables to it without needing the database.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from gratinglab.materials.nk import read_nk  # noqa: E402
from gratinglab.materials.refractiveindex import read_refractiveindex  # noqa: E402

OUT = ROOT / "src" / "gratinglab" / "materials" / "cc0_data"

#: The requested span. A dataset that does not reach an end is cut where it
#: stops, never extended.
RANGE_UM = (0.2, 25.0)

#: Absolute reflectance, 0.001 being 0.1 percentage point. The thinning
#: aims below it so the rounding of the written digits has room.
TOLERANCE = 0.001
_TARGET = 0.0008

#: |N_table - N_source| / max(1, |N_source|), N = n + ik: the index to
#: 0.001 absolute where |N| is near 1 (glasses) and 0.1% where it is large
#: (metals). Aimed below as the reflectance is.
INDEX_TOLERANCE = 0.001
_INDEX_TARGET = 0.0009

#: name: (database path under data/, short reference, form, what the sample was)
MATERIALS = {
    "Al": ("main/Al/nk/Rakic.yml", "Rakic 1995", "film",
           "Evaporated aluminium films, Kramers-Kronig analysis with the semiquantum model"),
    "Au": ("main/Au/nk/Olmon-ev.yml", "Olmon et al. 2012", "film", "Evaporated gold"),
    "Ag": ("main/Ag/nk/Yang.yml", "Yang et al. 2015", "film", "Template-stripped silver"),
    "Pt": ("main/Pt/nk/Tselin.yml", "Tselin et al. 2024", "film",
           "80 nm e-beam evaporated platinum film on quartz, ellipsometry and DFT"),
    "MgF2": ("main/MgF2/nk/Franta.yml", "Franta et al. 2017", "film",
             "134.2 nm e-beam evaporated polycrystalline MgF2 film on c-Si"),
    "SiO2": ("main/SiO2/nk/Franta-25C.yml", "Franta et al. 2016", "film",
             "878.4 nm e-beam evaporated SiO2 film on c-Si, deposited at 25 C"),
    "fused-silica": ("main/SiO2/nk/Franta.yml", "Franta et al. 2016", "bulk",
                     "Fused silica plate, 0.405 mm (SCHOTT Lithosil Q2)"),
}

DATABASE_CITATION = (
    "M. N. Polyanskiy, Refractiveindex.info database of optical constants, "
    "Sci. Data 11, 94 (2024). https://doi.org/10.1038/s41597-023-02898-2"
)
LICENSE_NOTE = (
    "The refractiveindex.info database is dedicated to the public domain under "
    "CC0 1.0 Universal (https://creativecommons.org/publicdomain/zero/1.0/). "
    "CC0 asks nothing, but the values are other people's measurements: cite "
    "the original paper and the database."
)


def reflectance(n, k):
    """Normal incidence from vacuum, |(N - 1)/(N + 1)|^2 with N = n + ik."""
    index = np.asarray(n) + 1j * np.asarray(k)
    return np.abs((index - 1.0) / (index + 1.0)) ** 2


def _clip(table):
    """Nodes in nm across the requested range: the ends plus every source
    point strictly inside, with the source's own n and k there."""
    low = max(RANGE_UM[0] * 1000.0, table.range_nm[0])
    high = min(RANGE_UM[1] * 1000.0, table.range_nm[1])
    inside = table.wavelength_nm[(table.wavelength_nm > low) & (table.wavelength_nm < high)]
    wl = np.concatenate([[low], inside, [high]])
    d, b = table.at(wl)
    return wl, 1.0 - d, b


def _check_points(wl):
    """Every node and every midpoint between two, where the error is read."""
    mid = 0.5 * (wl[:-1] + wl[1:])
    return np.sort(np.concatenate([wl, mid]))


def _thin(wl, n, k):
    """Greedy: from each kept node, the farthest next node whose chord keeps
    reflectance within the target of the source everywhere between."""
    points = _check_points(wl)
    source = np.interp(points, wl, n) + 1j * np.interp(points, wl, k)
    ref = reflectance(source.real, source.imag)
    keep = [0]
    i = 0
    while i < len(wl) - 1:
        j = i + 1
        while j + 1 < len(wl):
            span = (points >= wl[i]) & (points <= wl[j + 1])
            x = points[span]
            chord_n = np.interp(x, wl[[i, j + 1]], n[[i, j + 1]])
            chord_k = np.interp(x, wl[[i, j + 1]], k[[i, j + 1]])
            if np.max(np.abs(reflectance(chord_n, chord_k) - ref[span])) > _TARGET:
                break
            if np.max(_index_error(chord_n + 1j * chord_k, source[span])) > _INDEX_TARGET:
                break
            j += 1
        keep.append(j)
        i = j
    return np.array(keep)


def _index_error(table, source):
    return np.abs(table - source) / np.maximum(1.0, np.abs(source))


def _plain(html: str) -> str:
    text = re.sub(r"<[^>]+>", "", html)
    return re.sub(r"\s+", " ", text).strip()


def _metadata(path: Path):
    import yaml

    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    references = raw.get("REFERENCES", "")
    dois = re.findall(r"https://doi\.org/([^\"'>\s]+)", references)
    return _plain(references), dois, _plain(raw.get("COMMENTS", "")), raw.get("CONDITIONS")


def _commit(database: Path) -> "str | None":
    try:
        return subprocess.run(
            ["git", "-C", str(database), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def build(database: Path) -> int:
    data = database / "database" / "data"
    if not data.is_dir():
        raise SystemExit(f"{database} is not a refractiveindex.info-database checkout (no database/data)")
    commit = _commit(database)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (relative, short, form, sample) in MATERIALS.items():
        source_path = data / relative
        table = read_refractiveindex(source_path, name=name)
        wl, n, k = _clip(table)
        keep = _thin(wl, n, k)

        csv = OUT / f"{name}.csv"
        lines = [
            f"# cc0:{name}, {sample}.",
            f"# refractiveindex.info {relative}, CC0 1.0; see {name}.json for the paper.",
            "# Written by tools/cc0_tables.py; regenerate rather than edit.",
            "wavelength (um), n, k",
        ]
        lines += [f"{w / 1000.0:.8g}, {a:.8g}, {b:.8g}" for w, a, b in zip(wl[keep], n[keep], k[keep])]
        csv.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))

        # Read back what was written and judge it against the full source.
        written = read_nk(csv)
        points = _check_points(wl)
        d, b = written.at(points)
        source_n, source_k = np.interp(points, wl, n), np.interp(points, wl, k)
        worst = float(np.max(np.abs(reflectance(1.0 - d, b) - reflectance(source_n, source_k))))
        worst_index = float(np.max(_index_error((1.0 - d) + 1j * b, source_n + 1j * source_k)))
        if worst > TOLERANCE:
            raise SystemExit(f"{name}: reflectance error {worst:.2g} exceeds {TOLERANCE}")
        if worst_index > INDEX_TOLERANCE:
            raise SystemExit(f"{name}: index error {worst_index:.2g} exceeds {INDEX_TOLERANCE}")

        references, dois, comments, conditions = _metadata(source_path)
        shelf, book, _, page = Path(relative).with_suffix("").parts
        meta = {
            "name": f"cc0:{name}",
            "material": name,
            "form": form,
            "sample": sample,
            "table": csv.name,
            "columns": ["wavelength (um)", "n", "k"],
            "wavelength_um": [round(float(wl[0]) / 1000.0, 8), round(float(wl[-1]) / 1000.0, 8)],
            "points": int(len(keep)),
            "source": {
                "database": "refractiveindex.info",
                "repository": "https://github.com/polyanskiy/refractiveindex.info-database",
                "commit": commit,
                "dataset": f"database/data/{relative}",
                "page": f"https://refractiveindex.info/?shelf={shelf}&book={book}&page={page}",
                "wavelength_um": [round(table.range_nm[0] / 1000.0, 8), round(table.range_nm[1] / 1000.0, 8)],
                "points_in_range": int(len(wl)),
                "comments": comments,
                "conditions": conditions,
            },
            "reference": references,
            "short_reference": short,
            "doi": dois,
            "license": "CC0-1.0",
            "license_note": LICENSE_NOTE,
            "database_citation": DATABASE_CITATION,
            "resampling": {
                "criterion": "normal-incidence reflectance from vacuum within tolerance, "
                             "and |N - N_source| / max(1, |N_source|) within index_tolerance, "
                             "n and k linear in wavelength",
                "tolerance": TOLERANCE,
                "index_tolerance": INDEX_TOLERANCE,
                "max_reflectance_error": float(f"{worst:.3g}"),
                "max_index_error": float(f"{worst_index:.3g}"),
                "checked_at": "every source point in range and every midpoint between two",
            },
        }
        (OUT / f"{name}.json").write_bytes((json.dumps(meta, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
        print(f"{name:13s} {relative:30s} {wl[0]/1000:.4g}-{wl[-1]/1000:.4g} um  "
              f"{len(wl):5d} -> {len(keep):4d} points  max dR {worst:.2e}  dN {worst_index:.2e}")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("database", type=Path, help="a refractiveindex.info-database checkout")
    return build(parser.parse_args(argv).database)


if __name__ == "__main__":
    raise SystemExit(main())
