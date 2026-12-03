"""Central finite-difference operators (sparse)."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp


def second_derivative_matrix(n_points: int, spacing: float) -> sp.csr_matrix:
    r"""Second-derivative operator with Dirichlet boundaries.

    The central difference

    .. math:: \psi''(x_j) \approx \frac{\psi_{j+1} - 2\psi_j + \psi_{j-1}}{h^2}

    has local truncation error :math:`-\tfrac{h^2}{12}\psi''''(x_j) + O(h^4)`, i.e. it is
    second order. Neighbours outside the grid are the wall values, which are zero, so the
    matrix is tridiagonal, real and symmetric.
    """
    if n_points < 2:
        raise ValueError("n_points must be at least 2")
    if spacing <= 0:
        raise ValueError("spacing must be positive")
    main = np.full(n_points, -2.0)
    off = np.ones(n_points - 1)
    return (sp.diags([off, main, off], offsets=[-1, 0, 1], format="csr")) / spacing**2


def first_derivative_matrix(n_points: int, spacing: float) -> sp.csr_matrix:
    r"""Central first-derivative operator with Dirichlet boundaries (antisymmetric, real).

    :math:`\psi'(x_j) \approx (\psi_{j+1} - \psi_{j-1}) / 2h`, error :math:`O(h^2)`.
    """
    if n_points < 2:
        raise ValueError("n_points must be at least 2")
    if spacing <= 0:
        raise ValueError("spacing must be positive")
    off = np.ones(n_points - 1)
    return sp.diags([-off, off], offsets=[-1, 1], format="csr") / (2.0 * spacing)
