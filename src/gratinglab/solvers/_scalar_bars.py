r"""Thin-element diffraction by free-standing bars, for ``ScalarSolver``.

Slice 2 of ``docs/theory/scalar-transmission.md`` (§9): bars of the coating
standing in vacuum (``Problem.support``), optionally on a flat membrane,
vacuum on both sides. Called by :meth:`ScalarSolver.solve` in place of its
reflective path, and returns the whole scan: reflected orders, the orders
transmitted into the vacuum below, and the provenance.

Each column of the groove region, at normalised position ``t``, holds bar
material of thickness :math:`d(t) = g(t) - \min g` under vacuum for the rest
of the depth :math:`h`. The column transmits and reflects as a coherent slab,
internal reflections included (decided 2026-12-21):

.. math::
    \tau(t) = \frac{(1 - r^2)\,e}{1 - r^2 e^2}\, e^{ik(h - d)q_0}, \qquad
    \rho(t) = \frac{r\,(1 - e^2)}{1 - r^2 e^2}\, e^{2ik(h - d)q_0}, \qquad
    e = e^{ik\,d\,q_1}

with :math:`q_0 = \sin\gamma\cos\alpha` the incident wave's normal component
in vacuum, :math:`q_1 = \sqrt{n^2 - 1 + q_0^2}` its value in the bar, and
:math:`r` the Fresnel amplitude of the vacuum-bar interface for the
polarization (s: :math:`(q_0 - q_1)/(q_0 + q_1)`, p:
:math:`(n^2 q_0 - q_1)/(n^2 q_0 + q_1)`). A gap column, :math:`d = 0`, gives
:math:`\tau = e^{ikhq_0}` and :math:`\rho = 0`.

The phase is the order-free one: every order is a Fourier coefficient of the
same :math:`\tau` (or :math:`\rho`), and order :math:`m` carries
:math:`|G_m|^2\,|\cos\beta_m| / \cos\alpha`. Against RCWA it fitted better
than an order-dependent form at oblique incidence (§9), unlike the relief of
slice 1, where the light ends in the substrate and reciprocity decided it.
A membrane multiplies each transmitted order by its own slab transmittance at
that order's direction; the light it reflects, and multiple reflections
between it and the bars, are not modelled.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..geometry import cos_beta, is_propagating, sin_beta
from ..result import EfficiencyScan, Provenance, Transmission
from ._scalar_transmission import KLEIN_COOK_WARN, PHASE_DEPTH_WARN
from .base import UnsupportedConfiguration

#: Above this lateral walk-off of the incident ray across the bar height,
#: depth tan(alpha), as a fraction of the narrowest bar or gap at
#: mid-height, the bars shadow one another and a thin element is no longer
#: the physics. Measured on gold bars at 1.24 nm (period 200 nm, height
#: 500 nm, duty 0.5): the first orders stay within 2% of RCWA up to a
#: walk-off of 0.17 (2 degrees) and are 4% low at 0.26, 19% at 0.44; the zero
#: order is 10% high already at normal incidence and 30% at 0.17 (§9).
WALK_OFF_WARN = 0.17


def _slab(n, d, k, q0, polarization):
    """Amplitude transmittance and reflectance of a slab of index ``n``, thickness ``d``."""
    q1 = np.sqrt(n * n - 1.0 + q0 * q0 + 0j)
    q1 = np.where(q1.imag < 0.0, -q1, q1)  # the decaying (or forward) branch
    if polarization == "TE":
        r = (q0 - q1) / (q0 + q1)
    else:
        r = (n * n * q0 - q1) / (n * n * q0 + q1)
    e = np.exp(1j * k * d * q1)
    denominator = 1.0 - r * r * e * e
    return (1.0 - r * r) * e / denominator, r * (1.0 - e * e) / denominator


def _narrowest_run(thickness: NDArray[np.float64], depth: float) -> float:
    """Shortest bar or gap at mid-height, as a fraction of the period."""
    solid = thickness > 0.5 * depth
    if solid.all() or not solid.any():
        return 1.0
    # Runs of a periodic boolean sequence: rotate so it starts at a change.
    start = int(np.flatnonzero(solid != np.roll(solid, 1))[0])
    rolled = np.roll(solid, -start)
    edges = np.flatnonzero(np.diff(rolled.astype(np.int8)) != 0) + 1
    lengths = np.diff(np.concatenate(([0], edges, [len(rolled)])))
    return float(lengths.min()) / len(rolled)


def solve_bars(
    problem,
    illumination,
    wavelengths: NDArray[np.float64],
    orders: NDArray[np.int64],
    t: NDArray[np.float64],
    height: NDArray[np.float64],
    coating,
    quadrature_points: int,
    visibility: str,
    reflectivity_model: str,
    started: float,
    progress=None,
) -> EfficiencyScan:
    """The free-standing scan: see the module docstring."""
    import time

    from .. import __version__
    from ..materials import lookup

    if problem.roughness > 0:
        raise UnsupportedConfiguration(
            "scalar does not model roughness on free-standing bars: the "
            "Debye-Waller and Nevot-Croce factors are for a reflecting "
            "surface, and here most of the light goes through"
        )
    if visibility != "facet-normal":
        raise UnsupportedConfiguration(
            f"visibility={visibility!r} is for a reflecting relief; "
            "free-standing bars are a transmittance and have no masks"
        )

    sin_alpha = illumination.sin_alpha
    cos_alpha = illumination.cos_alpha
    sin_gamma = illumination.sin_gamma
    in_plane = sin_gamma == 1.0
    asked = illumination.polarization
    # Off-plane, the groove-referenced TE and TM are not the interface's s
    # and p, so the mean is used whatever was asked, as for slice 1.
    states = (asked,) if in_plane and asked != "unpolarized" else ("TE", "TM")

    membrane = problem.support.membrane
    membrane_constants = lookup(membrane.material) if membrane is not None else None
    n_bar = np.asarray(coating.n(wavelengths), dtype=np.complex128)
    n_mem = (
        np.asarray(membrane_constants.n(wavelengths), dtype=np.complex128)
        if membrane_constants is not None
        else None
    )
    for name, column in ((coating.name, n_bar), (getattr(membrane, "material", None), n_mem)):
        if column is not None and (column.imag < 0.0).any():
            raise ValueError(
                f"material {name!r} tabulates a negative absorption (gain); a "
                "passive grating cannot be built from it"
            )

    floor = float(height.min())
    thickness = height - floor
    depth = float(height.max() - floor)
    # exp(+2 pi i m t), not the reflective path's exp(-2 pi i m t). The
    # profile's t runs along -x (docs/conventions.md section 3), and the
    # column transmittance below carries its physical phase, exp(+i k n d)
    # under exp(-i omega t), rather than the conjugated phase the reflective
    # path pairs with its kernel. With the other sign a sawtooth's blaze
    # lands in the mirror order, which RCWA shows (section 9).
    kernel = np.exp(2j * np.pi * orders[:, None] * t[None, :])
    q0 = sin_gamma * cos_alpha

    reflected = np.zeros((len(wavelengths), len(orders)))
    transmitted = np.zeros_like(reflected)
    propagating = np.zeros_like(reflected, dtype=bool)
    phase_depth = 0.0

    for row, wavelength in enumerate(wavelengths):
        if progress is not None:
            progress(row, len(wavelengths))
        sines = sin_beta(orders, wavelength, problem.period, sin_alpha, sin_gamma)
        live = is_propagating(sines)
        if not live.any():
            continue
        k = 2.0 * np.pi / wavelength
        qm = sin_gamma * np.abs(cos_beta(sines[live]))
        flux = qm / q0
        r_sum = np.zeros(int(live.sum()))
        t_sum = np.zeros(int(live.sum()))
        for state in states:
            tau, rho = _slab(n_bar[row], thickness, k, q0, state)
            tau = tau * np.exp(1j * k * (depth - thickness) * q0)
            rho = rho * np.exp(2j * k * (depth - thickness) * q0)
            g_t = np.mean(tau[None, :] * kernel[live], axis=1)
            g_r = np.mean(rho[None, :] * kernel[live], axis=1)
            through = np.abs(g_t) ** 2
            if n_mem is not None:
                t_mem, _ = _slab(n_mem[row], membrane.thickness, k, qm, state)
                through = through * np.abs(t_mem) ** 2
            t_sum += flux * through
            r_sum += flux * np.abs(g_r) ** 2
        reflected[row, live] = r_sum / len(states)
        transmitted[row, live] = t_sum / len(states)
        propagating[row, live] = True

        # The phase guard was measured on lossless glass (slice 1, and the
        # glass bars of section 9), so it is judged only where the bars are
        # lossless. Absorbing bars, X-ray gold among them, are amplitude
        # gratings as much as phase ones: 500 nm of gold passes 1% at 1.24 nm,
        # and there a 1.7 pi phase left the first orders within 2% of RCWA.
        if n_bar[row].imag == 0.0:
            q1 = np.sqrt(n_bar[row] ** 2 - 1.0 + q0 * q0 + 0j)
            phase_depth = max(phase_depth, abs(float((q1 - q0).real)) * k * depth)

    if progress is not None:
        progress(len(wavelengths), len(wavelengths))

    # ------------ the guards ------------
    klein_cook = float(
        2.0 * np.pi * (wavelengths.max() / sin_gamma) * depth / problem.period**2
    )
    narrowest = _narrowest_run(thickness, depth)
    walk_off = depth * abs(sin_alpha / cos_alpha) / (narrowest * problem.period)

    warnings = [
        "free-standing bars: the zero order is the least reliable thin-element "
        "result. Against RCWA it read 10% and 17% high for gold bars at 1.24 "
        "and 2.48 nm at normal incidence (Q 0.10 and 0.20), and up to 0.085 "
        "high for glass bars at 500 nm, where the first orders agreed to 2% "
        "and 0.012. Check it with the rcwa solver -- see "
        "docs/theory/scalar-transmission.md section 9"
    ]
    if klein_cook > KLEIN_COOK_WARN:
        warnings.append(
            f"free-standing bars: the Klein-Cook parameter Q = 2 pi lambda h / "
            f"period^2 reaches {klein_cook:.3g}, above {KLEIN_COOK_WARN}; the "
            "bars are too tall for a thin element, so the orders couple on the "
            "way through. Use the rcwa solver here"
        )
    if phase_depth > PHASE_DEPTH_WARN * (1.0 + 1e-9):
        warnings.append(
            f"free-standing bars: the phase difference between a bar and a gap "
            f"reaches {phase_depth / np.pi:.3g} pi, above pi, in lossless bars; "
            "deep phase gratings measured 0.04 or more off RCWA even when thin. "
            "Use the rcwa solver here"
        )
    if walk_off > WALK_OFF_WARN:
        warnings.append(
            f"free-standing bars: the incident ray walks {walk_off:.3g} of the "
            f"narrowest bar or gap sideways across the bar height, above "
            f"{WALK_OFF_WARN}; the bars shadow one another, which a thin "
            "element cannot see. Use the rcwa solver here"
        )
    if asked != "unpolarized" and not in_plane:
        warnings.append(
            f"free-standing bars: the result is the unpolarized mean, not "
            f"{asked}, because in a conical mount the groove-referenced TE and "
            "TM are not the s and p of the bars' faces"
        )
    warnings.extend(coating.caveats(wavelengths))
    if membrane_constants is not None:
        warnings.extend(membrane_constants.caveats(wavelengths))
    totals = (np.where(propagating, reflected + transmitted, 0.0)).sum(axis=1)
    if float(totals.max()) > 1.01:
        warnings.append(
            f"free-standing bars: R + T reaches {float(totals.max()):.4f}, above "
            "unity, which a passive grating cannot do; the thin-element "
            "approximation is straying here"
        )

    notes = {
        "normalization": "absolute",
        "coating": f"{coating.name} ({coating.source})",
        "support": "free-standing in vacuum"
        + (f", on {membrane.material} {membrane.thickness:g} nm" if membrane else ""),
        "bar_model": "coherent slab per column (Airy), order-free phase",
        "polarization_states": list(states),
        "klein_cook_q": klein_cook,
        # Over the wavelengths where the bars are lossless; 0 if they absorb
        # everywhere, where the guard does not apply.
        "phase_depth": phase_depth,
        "walk_off": walk_off,
        "reflectivity_model": f"not consulted ({reflectivity_model!r} is for a relief)",
        "neglected": (
            "the membrane's own reflection, and multiple reflections between "
            "it and the bars"
            if membrane is not None
            else None
        ),
        "alpha_deg": illumination.alpha_deg,
        "gamma_deg": illumination.gamma_deg,
    }
    return EfficiencyScan(
        wavelengths=wavelengths,
        orders=orders,
        efficiency=reflected,
        propagating=propagating,
        transmission=Transmission(
            orders=orders, efficiency=transmitted, propagating=propagating.copy()
        ),
        provenance=Provenance(
            method="scalar",
            version=__version__,
            truncation=quadrature_points,
            converged=None,
            wall_time_s=time.perf_counter() - started,
            warnings=tuple(warnings),
            notes={key: value for key, value in notes.items() if value is not None},
        ),
    )
