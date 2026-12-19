"""Build the bundled X-ray scattering factors from LLNL's EPICS2025 photon library.

Writes ``src/gratinglab/materials/epics_data/<Symbol>.nff`` (``E(eV) f1 f2``,
the format :func:`~gratinglab.materials.factors.read_nff` reads) for each
element of :data:`ELEMENTS`, and ``metadata.json`` beside them. Those are the
whole of what ``coating="epics:<formula>[@<density>]`` can use. Run it with
the ENDF-format photon library downloaded from LLNL::

    curl -O https://nuclear.llnl.gov/EPICS/ENDF2025/EPDL2025.ALL
    python tools/epics_tables.py EPDL2025.ALL

EPICS is LLNL's, under the Creative Commons Attribution 4.0 licence (see
``epics_data/LICENSE.md``). What is written here is adapted from it, not
copied, as follows, and ``metadata.json`` says so:

- **f2** is the photoabsorption one, :math:`f_2 = E\\sigma_{pe}/(2 r_e h c)`,
  from the total photoionization cross section (MF=23, MT=522), interpolated
  linearly as the library's header says its cross sections are. The
  library's own anomalous scattering factors (MF=27, MT=505 and 506) are not
  used: on 2026-12-19 its imaginary factor read a constant 1.05 (Au) to 1.33
  (C) times the f2 of its own photoionization cross sections, at every
  energy, and the same factor above Chantler's FFAST values, while f2 from the
  cross sections agrees with FFAST to a few percent.
- **f1** is the Kramers–Kronig transform of that f2 over the whole tabulated
  range, 1 eV to 10 MeV, plus Henke's relativistic correction
  :math:`Z^* = Z - (Z/82.5)^{2.37}` (Henke, Gullikson and Davis 1993), as
  CXRO's tables are made.
- Both are sampled from 100 eV, below which the library's authors advise
  against its photoionization data, to 30 keV, and thinned: a point is
  dropped while linear interpolation in energy across it keeps f1 within
  0.1% (or 0.002 electrons) and f2 within 0.2% (or 1e-6 electrons) of the
  dense calculation at every point of it.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "src" / "gratinglab" / "materials" / "epics_data"

#: Elements bundled: grating coatings and substrates, multilayer and capping
#: materials, and the light elements of their compounds and oxides.
ELEMENTS = (
    "H", "B", "C", "N", "O", "F", "Mg", "Al", "Si", "Ti", "Cr", "Fe", "Co", "Ni",
    "Cu", "Mo", "Ru", "Rh", "Pd", "Ag", "Ta", "W", "Ir", "Pt", "Au",
)
Z = {s: i + 1 for i, s in enumerate(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu "
    "Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs "
    "Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au".split())}

E_LOW, E_HIGH = 100.0, 30000.0
F1_REL, F1_ABS = 1e-3, 2e-3
F2_REL, F2_ABS = 2e-3, 1e-6
RE_CM = 2.8179403262e-13        # classical electron radius, cm (CODATA 2018)
HC_EV_CM = 1.239841984e-4       # h c, eV cm


def _float(field: str) -> float:
    s = field.strip()
    if not s:
        return 0.0
    m = re.fullmatch(r"([+-]?[0-9.]+)([+-]\d+)", s)
    return float(m.group(1) + "e" + m.group(2)) if m else float(s)


def read_photoionization(path: Path) -> dict[int, np.ndarray]:
    """``{Z: [[E_eV, sigma_barn], ...]}`` from every MF=23, MT=522 section."""
    sections: dict[int, list[str]] = {}
    with open(path, encoding="ascii", errors="replace") as handle:
        for line in handle:
            if len(line) < 75 or line[70:72] != "23" or line[72:75] != "522":
                continue
            sections.setdefault(int(line[66:70]), []).append(line)
    out = {}
    for lines in sections.values():
        za = _float(lines[0][0:11])
        nr, npoints = int(lines[1][44:55]), int(lines[1][55:66])
        values = []
        for line in lines[2 + (2 * nr + 5) // 6:]:
            values += [_float(line[11 * i:11 * i + 11]) for i in range(6) if line[11 * i:11 * i + 11].strip()]
        out[int(za) // 1000] = np.asarray(values[: 2 * npoints]).reshape(-1, 2)
    return out


def f2_from(energy: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    s = np.interp(energy, sigma[:, 0], sigma[:, 1], left=0.0, right=0.0) * 1e-24
    return s * energy / (2 * RE_CM * HC_EV_CM)


def scattering_factors(z: int, sigma: np.ndarray, energy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(f1, f2)`` at ``energy`` eV by Kramers-Kronig, principal value by subtraction."""
    tab = sigma[:, 0]
    grid = np.unique(np.concatenate([np.geomspace(1.0, 1.0e7, 28000), tab[(tab >= 1.0) & (tab <= 1.0e7)]]))
    f2g = f2_from(grid, sigma)
    g = grid * f2g
    lo, hi = grid[0], grid[-1]
    f1 = np.empty_like(energy)
    for i, e in enumerate(energy):
        ge = e * np.interp(e, grid, f2g)
        with np.errstate(divide="ignore", invalid="ignore"):
            integrand = (g - ge) / (e * e - grid * grid)
        bad = ~np.isfinite(integrand)
        if bad.any():
            integrand[bad] = np.interp(grid[bad], grid[~bad], integrand[~bad])
        pv = (np.log(abs((e + hi) / (e - hi))) - np.log(abs((e + lo) / (e - lo)))) / (2 * e)
        f1[i] = z - (z / 82.5) ** 2.37 + (2 / np.pi) * (np.trapezoid(integrand, grid) + ge * pv)
    return f1, f2_from(energy, sigma)


def thin(energy: np.ndarray, f1: np.ndarray, f2: np.ndarray) -> np.ndarray:
    keep = {0, len(energy) - 1}
    tol1 = np.maximum(F1_REL * np.abs(f1), F1_ABS)
    tol2 = np.maximum(F2_REL * np.abs(f2), F2_ABS)
    while True:
        idx = np.array(sorted(keep))
        e1 = np.abs(np.interp(energy, energy[idx], f1[idx]) - f1) / tol1
        e2 = np.abs(np.interp(energy, energy[idx], f2[idx]) - f2) / tol2
        worst = np.maximum(e1, e2)
        if worst.max() <= 1:
            return idx
        keep.add(int(np.argmax(worst)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("epdl", type=Path, help="EPDL2025.ALL, ENDF format, from LLNL")
    args = parser.parse_args()
    sigma = read_photoionization(args.epdl)
    OUT.mkdir(parents=True, exist_ok=True)
    dense = np.geomspace(E_LOW, E_HIGH, 9000)
    entries = {}
    for symbol in ELEMENTS:
        z = Z[symbol]
        tab = sigma[z]
        edges = tab[:, 0][(tab[:, 0] > E_LOW) & (tab[:, 0] < E_HIGH)]
        energy = np.unique(np.concatenate([dense, edges]))
        f1, f2 = scattering_factors(z, tab, energy)
        idx = thin(energy, f1, f2)
        with open(OUT / f"{symbol}.nff", "w", encoding="utf-8") as handle:
            handle.write(f"# {symbol} (Z={z}): f1, f2 from LLNL EPICS2025 (EPDL2025), CC BY 4.0, adapted:\n")
            handle.write("# f2 from photoionization (MF23/MT522), f1 by Kramers-Kronig + Henke Z*.\n")
            handle.write("# See metadata.json and LICENSE.md beside this file.\n")
            handle.write("E(eV)        f1           f2\n")
            for i in idx:
                handle.write(f"{energy[i]:.6g} {f1[i]:.6g} {f2[i]:.6g}\n")
        entries[symbol] = {"Z": z, "rows": int(len(idx)), "energy_ev": [E_LOW, E_HIGH]}
        print(f"{symbol:3s} {len(idx):5d} rows")
    meta = {
        "about": "X-ray atomic scattering factors f1, f2 for coating=\"epics:<formula>[@<density>]\", "
                 "adapted from the EPICS2025 photon library (EPDL2025) of Lawrence Livermore National Laboratory.",
        "source": {"library": "EPICS2025, EPDL2025 (photon interaction data), ENDF-6 format",
                   "publisher": "Lawrence Livermore National Laboratory",
                   "url": "https://nuclear.llnl.gov/EPICS/",
                   "file": "https://nuclear.llnl.gov/EPICS/ENDF2025/EPDL2025.ALL",
                   "evaluation": "D. E. Cullen et al.; see IAEA-NDS-225 (2017), IAEA-NDS-228 (2019), IAEA-NDS-242 (2023)"},
        "license": "CC-BY-4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "attribution": "Contains data adapted from EPICS2025 (EPDL2025), Lawrence Livermore National Laboratory, "
                       "used under CC BY 4.0. Changes: f2 computed from the photoionization cross sections, f1 by "
                       "Kramers-Kronig with Henke's relativistic correction, sampled 100 eV to 30 keV and thinned.",
        "changes": __doc__.split("as follows, and ``metadata.json`` says so:")[1].strip(),
        "validity": "Independent-atom values: unreliable within tens of eV of an absorption edge, where chemical "
                    "state matters, and not given below 100 eV, where the library's authors advise against its "
                    "photoionization data. Between 100 and 250 eV they differ more from other compilations.",
        "thinning": {"f1": [F1_REL, F1_ABS], "f2": [F2_REL, F2_ABS], "interpolation": "linear in energy"},
        "elements": entries,
    }
    (OUT / "metadata.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
