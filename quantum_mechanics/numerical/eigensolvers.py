"""Eigensolvers for Hermitian Hamiltonians, with a consistent normalisation convention."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.numerical.hamiltonian import is_hermitian

Method = Literal["sparse", "dense"]


@dataclass(frozen=True)
class EigenResult:
    """Lowest eigenpairs of a Hamiltonian on a grid.

    ``states[:, n]`` is the n-th eigenfunction sampled at the interior grid points, normalised so
    that ``sum |psi|^2 * h = 1`` (the discrete form of the integral of |psi|^2 dx).
    Energies are ascending.
    """

    energies: np.ndarray
    states: np.ndarray
    grid: Grid1D

    @property
    def n_states(self) -> int:
        return self.energies.size


def normalise(states: np.ndarray, spacing: float) -> np.ndarray:
    """Scale each column so that sum |psi|^2 h = 1."""
    norms = np.sqrt(np.sum(np.abs(states) ** 2, axis=0) * spacing)
    return states / norms


def fix_sign(states: np.ndarray, rel_threshold: float = 1e-8) -> np.ndarray:
    """Make the first non-negligible component of each real eigenvector positive.

    Eigenvectors are only defined up to a sign (a phase for complex ones); this fixes a
    deterministic convention so results are reproducible and comparable to analytic functions.
    """
    out = states.copy()
    for n in range(out.shape[1]):
        col = out[:, n]
        idx = np.argmax(np.abs(col) > rel_threshold * np.max(np.abs(col)))
        if np.real(col[idx]) < 0:
            out[:, n] = -col
    return out


def _gershgorin_lower_bound(H: sp.csr_matrix) -> float:
    diag = H.diagonal().real
    radius = np.asarray(abs(H).sum(axis=1)).ravel() - np.abs(H.diagonal())
    return float(np.min(diag - radius))


def solve_lowest(
    H: sp.csr_matrix,
    grid: Grid1D,
    n_states: int = 5,
    method: Method = "sparse",
    tol: float = 0.0,
    hermitian_atol: float = 1e-12,
) -> EigenResult:
    """Lowest ``n_states`` eigenpairs of the real symmetric Hamiltonian ``H``.

    ``method="sparse"`` uses ARPACK in shift-invert mode around a Gershgorin lower bound of the
    spectrum, which converges to the lowest eigenvalues quickly and reliably. ``method="dense"``
    uses LAPACK ``eigh`` and is O(N^3): intended for small N and for cross-checking.
    ``tol`` is the ARPACK relative accuracy (0 means machine precision).
    """
    n = grid.n_points
    if H.shape != (n, n):
        raise ValueError(f"H has shape {H.shape}, expected ({n}, {n})")
    if not 1 <= n_states < n:
        raise ValueError("n_states must satisfy 1 <= n_states < n_points")
    if not is_hermitian(H, atol=hermitian_atol):
        raise ValueError("Hamiltonian is not Hermitian within the requested tolerance")

    if method == "dense":
        w, v = np.linalg.eigh(H.toarray())
        w, v = w[:n_states], v[:, :n_states]
    elif method == "sparse":
        scale = float(abs(H).max())
        sigma = _gershgorin_lower_bound(H) - 1e-3 * scale
        w, v = spla.eigsh(H.tocsc(), k=n_states, sigma=sigma, which="LM", tol=tol)
        order = np.argsort(w)
        w, v = w[order], v[:, order]
    else:
        raise ValueError(f"unknown method {method!r}")

    states = fix_sign(normalise(v, grid.spacing))
    return EigenResult(energies=w, states=states, grid=grid)
