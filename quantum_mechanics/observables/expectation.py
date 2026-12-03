"""Expectation values on a grid: <psi|A|psi> with the discrete inner product sum(.) * h."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp


def inner_product(phi: np.ndarray, psi: np.ndarray, spacing: float) -> complex:
    """<phi|psi> = sum conj(phi) psi h (the discrete form of the integral over x)."""
    return complex(np.vdot(phi, psi) * spacing)


def norm_squared(psi: np.ndarray, spacing: float) -> float:
    """<psi|psi>, which should be 1 for a normalised state."""
    return float(np.sum(np.abs(psi) ** 2) * spacing)


def expectation(psi: np.ndarray, operator: sp.spmatrix | np.ndarray, spacing: float) -> complex:
    """<psi|A|psi> for a matrix operator A acting on the grid values."""
    return inner_product(psi, operator @ psi, spacing)


def expectation_diagonal(psi: np.ndarray, values: np.ndarray, spacing: float) -> float:
    """<psi|f(x)|psi> = sum |psi|^2 f(x) h for a multiplicative operator."""
    return float(np.sum(np.abs(psi) ** 2 * values) * spacing)
