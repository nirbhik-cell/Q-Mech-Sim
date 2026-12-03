"""Position moments <x> and <x^2>."""

from __future__ import annotations

import numpy as np

from quantum_mechanics.observables.expectation import expectation_diagonal


def mean_position(psi: np.ndarray, x: np.ndarray, spacing: float) -> float:
    return expectation_diagonal(psi, x, spacing)


def mean_position_squared(psi: np.ndarray, x: np.ndarray, spacing: float) -> float:
    return expectation_diagonal(psi, x**2, spacing)


def probability_in_interval(psi: np.ndarray, x: np.ndarray, lo: float, hi: float) -> float:
    """Probability of finding the particle in [lo, hi]: the integral of |psi|^2 over the interval.

    The density is interpolated linearly to the interval ends and integrated with the
    trapezoid rule, so the result is second order in the grid spacing and does not jump as the
    ends cross grid points. The interval is clipped to the grid.
    """
    if hi < lo:
        raise ValueError("hi must be >= lo")
    rho = np.abs(psi) ** 2
    lo, hi = max(lo, float(x[0])), min(hi, float(x[-1]))
    if hi <= lo:
        return 0.0
    inside = (x > lo) & (x < hi)
    xs = np.concatenate(([lo], x[inside], [hi]))
    rs = np.concatenate(([np.interp(lo, x, rho)], rho[inside], [np.interp(hi, x, rho)]))
    return float(np.trapezoid(rs, xs))
