r"""Thin-element transmission into a lossless substrate, for ``ScalarSolver``.

Slice 1 of ``docs/theory/scalar-transmission.md``: a relief cut into a
substrate of real index ``n``, vacuum above, the light transmitted into the
substrate. Called by :meth:`ScalarSolver.solve`; it reads the problem's
height samples and the resolved coating, and returns a
:class:`~gratinglab.result.Transmission` plus the numbers its validity guards
need. Nothing here touches the reflected orders.

Every formula is the reflective one with the substrate index put in
(``docs/conventions.md`` §3, §4, §9):

.. math::
    G_m = \int_0^1 e^{i\Phi_m(t)}\, e^{-2\pi i m t}\,dt, \qquad
    \Phi_m(t) = k\,g(t)\,\sin\gamma\,\left[\cos\alpha + n'\cos\beta'_m\right]

with :math:`\cos\beta'_m < 0`, the transmitted branch. The material lies at
``y <= g``, so a raised surface shortens the path in vacuum and lengthens the
one in the substrate, and that is what the sign of :math:`\cos\beta'_m` says.
The phase depends on the order for the reason the reflective one does: it is
what keeps the result reciprocal (``scalar-transmission.md`` §2, chosen
2026-12-20 over the order-free phase).

A conical mount reduces to an in-plane one at the reduced wavelength
:math:`\lambda/\sin\gamma`, as for reflection. The component along the grooves
is conserved across the interface, so the substrate behaves in the reduced
problem as a medium of index

.. math::
    n' = \sqrt{n^2 - \cos^2\gamma}\,/\,\sin\gamma

and :math:`n'\sin\beta'_m` is the same :math:`\sin\beta_m` the grating
equation gives in vacuum. In plane, :math:`n' = n`.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from ..geometry import sin_beta
from ..result import Transmission

#: Above this Klein-Cook parameter Q = 2 pi lambda h / (n period^2), at the
#: reduced wavelength, the groove region is thick enough that the orders
#: couple on the way through and a thin-element phase is no longer the
#: physics. Every case measured at or below it, with a phase depth of pi or
#: less, agreed with RCWA to 0.01 (scalar-transmission.md §5).
KLEIN_COOK_WARN = 0.17

#: Above this phase depth across the groove, even a thin grating misses
#: RCWA: every 2 pi-deep case measured missed by 0.04 or more at Q = 0.021,
#: because scalar theory makes such a groove invisible or perfectly blazed
#: and its real edges scatter.
PHASE_DEPTH_WARN = np.pi


@dataclass(frozen=True)
class TransmittedRun:
    """What :func:`transmit` found, for the scan and its provenance."""

    transmission: Transmission
    #: Rows of the scan where the substrate is lossless and orders were filled.
    lossless: NDArray[np.bool_]
    #: Largest Klein-Cook Q over the lossless rows.
    klein_cook: float
    #: Largest zero-order phase depth over the lossless rows, in radians.
    phase_depth: float
    #: Which interface factor was applied: "TE", "TM" or "unpolarized".
    factor: str


def effective_index(n: NDArray[np.float64], sin_gamma: float) -> NDArray[np.float64]:
    """The substrate's index in the reduced, in-plane problem (module docstring)."""
    cos_gamma2 = 1.0 - sin_gamma**2
    return np.sqrt(n**2 - cos_gamma2) / sin_gamma


def interface_factor(
    cos_in: NDArray[np.float64] | float,
    kz_out: NDArray[np.float64],
    n: float,
    polarization: str,
) -> NDArray[np.float64]:
    r"""Flat-interface Fresnel power transmittance from vacuum into index ``n``.

    ``cos_in`` is the cosine of the true angle of incidence and ``kz_out`` the
    normal wavevector component in the substrate over the vacuum wavenumber,
    :math:`n\,|\cos\theta_t|`. With :math:`A` and :math:`B` those two,

    .. math::
        T_s = \frac{4AB}{(A+B)^2}, \qquad
        T_p = \frac{4n^2AB}{(n^2A+B)^2}

    and ``"unpolarized"`` is their mean. Both are unchanged when the two media
    swap roles, which is why the factor leaves reciprocity intact, and
    :math:`T_s` is the symmetric flux obliquity of the reflective solver with
    the index put in. It gives the zero order the plain Fresnel transmittance
    in the shallow-groove limit.
    """
    a = np.asarray(cos_in, dtype=np.float64)
    b = np.asarray(kz_out, dtype=np.float64)
    ts = 4.0 * a * b / (a + b) ** 2
    if polarization == "TE":
        return ts
    tp = 4.0 * n**2 * a * b / (n**2 * a + b) ** 2
    if polarization == "TM":
        return tp
    return 0.5 * (ts + tp)


def transmitted_orders(
    wavelengths: NDArray[np.float64],
    period: float,
    sin_alpha: float,
    sin_gamma: float,
    n_eff: NDArray[np.float64],
) -> NDArray[np.int64]:
    """Every order that propagates in the substrate at any lossless wavelength.

    ``n_eff`` is NaN where the substrate absorbs, and those rows add nothing.
    """
    reach = np.where(np.isfinite(n_eff), n_eff, 0.0)
    lo = hi = 0
    for wavelength, top in zip(wavelengths, reach):
        if top <= 0.0:
            continue
        step = wavelength / (period * sin_gamma)
        # n' sin b'_m = m step - sin a, propagating while |.| <= n'.
        lo = min(lo, int(np.ceil((sin_alpha - top) / step)))
        hi = max(hi, int(np.floor((sin_alpha + top) / step)))
    return np.arange(lo, hi + 1, dtype=np.int64)


def transmit(
    t: NDArray[np.float64],
    height: NDArray[np.float64],
    depth: float,
    period: float,
    wavelengths: NDArray[np.float64],
    index: NDArray[np.complex128],
    sin_alpha: float,
    cos_alpha: float,
    sin_gamma: float,
    polarization: str,
) -> TransmittedRun | None:
    """Transmitted orders for a relief on a substrate of complex ``index``.

    Returns ``None`` when the substrate absorbs at every wavelength, since an
    absorbing substrate has no far field to call an order
    (:class:`~gratinglab.result.Transmission`). A row where it absorbs is
    zero with ``propagating`` false, the rule for every other order.

    A conical mount takes the unpolarized interface factor whatever was
    asked: TE and TM are referenced to the grooves, the Fresnel s and p to
    the plane of incidence, and off-plane the two frames differ. The caller
    says so in a warning.
    """
    lossless = index.imag == 0.0
    if not lossless.any():
        return None
    in_plane = sin_gamma == 1.0
    factor = polarization if in_plane else "unpolarized"

    n_real = index.real
    n_eff = np.full(len(wavelengths), np.nan)
    n_eff[lossless] = effective_index(n_real[lossless], sin_gamma)
    orders = transmitted_orders(wavelengths, period, sin_alpha, sin_gamma, n_eff)
    if 2 * int(np.abs(orders).max()) >= len(t):
        raise ValueError(
            f"quadrature_points={len(t)} cannot resolve transmitted order "
            f"{int(np.abs(orders).max())}; Nyquist needs more than "
            f"{2 * int(np.abs(orders).max())}"
        )
    kernel = np.exp(-2j * np.pi * orders[:, None] * t[None, :])

    efficiency = np.zeros((len(wavelengths), len(orders)))
    propagating = np.zeros_like(efficiency, dtype=bool)
    q_max = 0.0
    depth_max = 0.0

    for row in np.flatnonzero(lossless):
        wavelength = wavelengths[row]
        ne = n_eff[row]
        sines = sin_beta(orders, wavelength, period, sin_alpha, sin_gamma)
        live = np.abs(sines) <= ne
        # n' cos b'_m, negative on the transmitted branch.
        n_cos = -np.sqrt(ne**2 - sines[live] ** 2)

        phase = (2.0 * np.pi / wavelength) * height * sin_gamma
        phi = phase[None, :] * (cos_alpha + n_cos)[:, None]
        amplitude = np.mean(np.exp(1j * phi) * kernel[live], axis=1)
        # The true normal components: sin(gamma) cos(alpha) in vacuum,
        # sin(gamma) n' |cos b'_m| in the substrate.
        weight = interface_factor(
            sin_gamma * cos_alpha, sin_gamma * np.abs(n_cos), n_real[row], factor
        )
        efficiency[row, live] = weight * np.abs(amplitude) ** 2
        propagating[row, live] = True

        q_max = max(
            q_max,
            2.0 * np.pi * (wavelength / sin_gamma) * depth / (n_real[row] * period**2),
        )
        zero = np.abs(sin_beta(0, wavelength, period, sin_alpha, sin_gamma)) <= ne
        if zero:
            n_cos0 = -np.sqrt(ne**2 - sin_alpha**2)
            depth_max = max(
                depth_max,
                (2.0 * np.pi / wavelength) * depth * sin_gamma * abs(cos_alpha + n_cos0),
            )

    return TransmittedRun(
        transmission=Transmission(
            orders=orders, efficiency=efficiency, propagating=propagating
        ),
        lossless=lossless,
        klein_cook=q_max,
        phase_depth=depth_max,
        factor=factor,
    )


def guard_warnings(run: TransmittedRun, polarization: str) -> list[str]:
    """The provenance warnings a transmitted run earns."""
    warnings: list[str] = []
    if run.klein_cook > KLEIN_COOK_WARN:
        warnings.append(
            f"transmission: the Klein-Cook parameter Q = 2 pi lambda h / "
            f"(n period^2) reaches {run.klein_cook:.3g}, above "
            f"{KLEIN_COOK_WARN}; the groove region is too thick for a "
            "thin-element phase, so the orders couple on the way through. "
            "Use the rcwa solver for the transmitted orders here -- see "
            "docs/theory/scalar-transmission.md section 5"
        )
    if run.phase_depth > PHASE_DEPTH_WARN * (1.0 + 1e-9):
        warnings.append(
            f"transmission: the phase depth across the groove reaches "
            f"{run.phase_depth / np.pi:.3g} pi, above pi; scalar theory has "
            "measured 0.04 or more high against RCWA on gratings this deep "
            "even when they are thin, because the real groove edges scatter. "
            "Use the rcwa solver for the transmitted orders here -- see "
            "docs/theory/scalar-transmission.md section 5"
        )
    if run.factor != polarization:
        warnings.append(
            f"transmission: the interface factor is the unpolarized mean, not "
            f"{polarization}, because in a conical mount the groove-referenced "
            "TE and TM are not the s and p of the interface"
        )
    if not run.lossless.all():
        warnings.append(
            f"transmission: the substrate absorbs at {int((~run.lossless).sum())} "
            f"of {len(run.lossless)} wavelengths, where no order is recorded as "
            "transmitted; an absorbing substrate has no far field to call one"
        )
    return warnings
