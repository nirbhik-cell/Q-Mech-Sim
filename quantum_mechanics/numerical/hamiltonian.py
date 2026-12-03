"""Hamiltonian construction for one particle in one dimension."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from quantum_mechanics.numerical.finite_difference import second_derivative_matrix
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def build_hamiltonian(
    grid: Grid1D,
    potential: np.ndarray | None = None,
    units: UnitSystem = DIMENSIONLESS,
) -> sp.csr_matrix:
    r"""Sparse matrix :math:`H = -\frac{\hbar^2}{2m} D_2 + \operatorname{diag}(V)`.

    ``potential`` holds V at the interior grid points (zero if omitted: the infinite well,
    whose walls are imposed by the Dirichlet boundary condition).
    """
    n = grid.n_points
    kinetic = -units.kinetic_prefactor * second_derivative_matrix(n, grid.spacing)
    if potential is None:
        return kinetic.tocsr()
    potential = np.asarray(potential, dtype=float)
    if potential.shape != (n,):
        raise ValueError(f"potential must have shape ({n},), got {potential.shape}")
    return (kinetic + sp.diags(potential, format="csr")).tocsr()


def hermiticity_defect(matrix: sp.spmatrix | np.ndarray) -> float:
    """Largest absolute entry of ``A - A^dagger`` (zero for a Hermitian matrix)."""
    if sp.issparse(matrix):
        diff = matrix - matrix.conj().T
        return float(abs(diff).max()) if diff.nnz else 0.0
    return float(np.max(np.abs(matrix - matrix.conj().T)))


def is_hermitian(matrix: sp.spmatrix | np.ndarray, atol: float = 1e-12) -> bool:
    """True if ``A`` equals ``A^dagger`` to within ``atol`` relative to its largest entry."""
    scale = abs(matrix).max() if sp.issparse(matrix) else np.max(np.abs(matrix))
    return hermiticity_defect(matrix) <= atol * float(scale)
