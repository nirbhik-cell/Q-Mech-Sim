r"""Closed-form transmission probabilities used as references.

All functions take energies ``E`` (scalar or array) in the unit system's energy unit and are for a
particle incident from the left with the same potential (zero) on both sides unless stated.
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def rectangular_barrier_transmission(
    energy: np.ndarray | float,
    height: float,
    width: float,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""Transmission through :math:`V=V_0` for :math:`0<x<a`.

    .. math::
        T = \Big[1 + \frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\Big]^{-1}\ (E<V_0),\qquad
        T = \Big[1 + \frac{V_0^2\sin^2 qa}{4E(E-V_0)}\Big]^{-1}\ (E>V_0),

    with :math:`\kappa,q=\sqrt{2m|V_0-E|}/\hbar`. At :math:`E=V_0` the limit
    :math:`[1 + mV_0a^2/2\hbar^2]^{-1}` is used. For :math:`\kappa a\gtrsim350` the hyperbolic sine
    overflows; the result is then returned as 0.0, which is correct to double precision.
    """
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    out = np.empty_like(e)
    hb, m = units.hbar, units.mass
    for i, en in enumerate(e):
        if en <= 0:
            raise ValueError("energies must be positive")
        if np.isclose(en, height, rtol=1e-12, atol=0.0):
            out[i] = 1.0 / (1.0 + m * height * width**2 / (2.0 * hb**2))
        elif en < height:
            kappa = np.sqrt(2.0 * m * (height - en)) / hb
            arg = kappa * width
            if arg > 350.0:
                out[i] = 0.0
            else:
                out[i] = 1.0 / (1.0 + height**2 * np.sinh(arg) ** 2 / (4.0 * en * (height - en)))
        else:
            q = np.sqrt(2.0 * m * (en - height)) / hb
            out[i] = 1.0 / (1.0 + height**2 * np.sin(q * width) ** 2 / (4.0 * en * (en - height)))
    return out


def step_transmission(
    energy: np.ndarray | float, height: float, units: UnitSystem = DIMENSIONLESS
) -> np.ndarray:
    r"""Transmission over a single step :math:`V=0\to V_0`: :math:`4k_1k_2/(k_1+k_2)^2` for
    :math:`E>V_0` (flux-normalised) and 0 below."""
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    k1 = np.sqrt(2.0 * units.mass * e) / units.hbar
    k2 = np.sqrt(2.0 * units.mass * np.clip(e - height, 0.0, None)) / units.hbar
    return np.where(e > height, 4.0 * k1 * k2 / (k1 + k2) ** 2, 0.0)


def poschl_teller_transmission(
    energy: np.ndarray | float,
    height: float,
    alpha: float,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""Exact transmission through the smooth barrier :math:`V(x)=V_0/\cosh^2(\alpha x)`.

    With :math:`k=\sqrt{2mE}/\hbar` and :math:`s=8mV_0/(\hbar^2\alpha^2)`
    (Landau and Lifshitz, *Quantum Mechanics*, the section on transmission through a barrier):

    .. math::
        T = \frac{\sinh^2(\pi k/\alpha)}
                 {\sinh^2(\pi k/\alpha) + \cosh^2\!\big(\tfrac{\pi}{2}\sqrt{s-1}\big)}\ (s>1),
        \qquad
        T = \frac{\sinh^2(\pi k/\alpha)}
                 {\sinh^2(\pi k/\alpha) + \cos^2\!\big(\tfrac{\pi}{2}\sqrt{1-s}\big)}\ (s<1).

    This is the smooth-barrier reference with no staircase or grid involved. It is checked here
    against the independent transfer-matrix solver.
    """
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    k = np.sqrt(2.0 * units.mass * e) / units.hbar
    s = 8.0 * units.mass * height / (units.hbar**2 * alpha**2)
    sh2 = np.sinh(np.pi * k / alpha) ** 2
    if s > 1.0:
        other = np.cosh(0.5 * np.pi * np.sqrt(s - 1.0)) ** 2
    else:
        other = np.cos(0.5 * np.pi * np.sqrt(1.0 - s)) ** 2
    return sh2 / (sh2 + other)


def wkb_transmission(
    energy: float,
    x: np.ndarray,
    potential: np.ndarray,
    units: UnitSystem = DIMENSIONLESS,
) -> float:
    r"""WKB tunnelling estimate :math:`T\approx\exp(-2\int\kappa\,dx)` with
    :math:`\kappa=\sqrt{2m(V-E)}/\hbar` over the region where :math:`V>E`.

    It has no prefactor and is only meant for a thick, smooth barrier far below the top; the
    comparison with the exact result is part of the validation, not an assumption.
    """
    kappa = np.sqrt(2.0 * units.mass * np.clip(potential - energy, 0.0, None)) / units.hbar
    return float(np.exp(-2.0 * np.trapezoid(kappa, x)))
