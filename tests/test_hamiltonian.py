import numpy as np
import pytest
import scipy.sparse as sp

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.numerical.hamiltonian import build_hamiltonian, is_hermitian
from quantum_mechanics.units import DIMENSIONLESS, si


def test_hamiltonian_is_sparse_tridiagonal_hermitian():
    g = Grid1D(0.0, 1.0, 100)
    H = build_hamiltonian(g)
    assert sp.issparse(H)
    assert H.nnz == 3 * 100 - 2
    assert is_hermitian(H)


def test_matrix_entries_match_formula():
    g = Grid1D(0.0, 1.0, 9)  # h = 0.1
    H = build_hamiltonian(g).toarray()
    assert H[0, 0] == pytest.approx(1.0 / 0.1**2)  # hbar^2/(m h^2)
    assert H[0, 1] == pytest.approx(-0.5 / 0.1**2)


def test_potential_added_on_diagonal():
    g = Grid1D(0.0, 1.0, 9)
    V = np.linspace(0, 1, 9)
    diff = build_hamiltonian(g, V) - build_hamiltonian(g)
    assert np.allclose(diff.diagonal(), V)


def test_wrong_potential_shape_rejected():
    with pytest.raises(ValueError):
        build_hamiltonian(Grid1D(0.0, 1.0, 9), np.zeros(5))


def test_non_hermitian_detected():
    A = sp.csr_matrix(np.array([[1.0, 2.0], [0.0, 1.0]]))
    assert not is_hermitian(A)


def test_units_scale_kinetic_term():
    g = Grid1D(0.0, 1.0, 9)
    units = si()
    ratio = (
        build_hamiltonian(g, units=units)[0, 0] / build_hamiltonian(g, units=DIMENSIONLESS)[0, 0]
    )
    assert ratio == pytest.approx(units.hbar**2 / units.mass)
    # Hermiticity check is relative, so it works at SI magnitudes (~1e-20 J)
    assert is_hermitian(build_hamiltonian(g, units=units))
