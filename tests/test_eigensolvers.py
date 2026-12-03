import numpy as np
import pytest
import scipy.sparse as sp

from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.numerical.eigensolvers import solve_lowest
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.numerical.hamiltonian import build_hamiltonian
from quantum_mechanics.systems import InfiniteSquareWell
from quantum_mechanics.units import si


@pytest.fixture(scope="module")
def well():
    return InfiniteSquareWell(length=1.0)


def test_eigenvalues_real_sorted_positive(well):
    r = well.solve(400, n_states=6)
    assert np.isrealobj(r.energies)
    assert np.all(np.diff(r.energies) > 0)
    assert r.energies[0] > 0


def test_solver_reproduces_discrete_spectrum_to_rounding(well):
    """Separates solver error from discretisation error: matrix eigenvalues are known exactly."""
    n = 300
    r = well.solve(n, n_states=6)
    assert np.allclose(r.energies, well.discrete_energies(n, 6), rtol=1e-11)


def test_matches_analytic_energies_to_discretisation_error(well):
    r = well.solve(1000, n_states=5)
    assert np.all(well.relative_energy_errors(r) < 1e-4)


def test_sparse_and_dense_agree(well):
    a = well.solve(200, n_states=5, method="sparse")
    b = well.solve(200, n_states=5, method="dense")
    assert np.allclose(a.energies, b.energies, rtol=1e-10)
    assert np.allclose(np.abs(a.states), np.abs(b.states), atol=1e-8)


def test_eigenvectors_orthonormal(well):
    r = well.solve(300, n_states=6)
    gram = r.states.T @ r.states * r.grid.spacing
    assert np.allclose(gram, np.eye(6), atol=1e-10)


def test_eigenfunctions_match_analytic(well):
    r = well.solve(2000, n_states=4)
    x = r.grid.x
    for n in range(1, 5):
        exact = well.analytic_wavefunction(n, x)
        # The discrete eigenvectors are sin(n pi j/(N+1)) exactly, and the discrete normalisation
        # of that vector equals the analytic one, so only rounding error remains (not O(h^2)).
        assert np.max(np.abs(r.states[:, n - 1] - exact)) < 1e-9


def test_sign_convention_is_deterministic(well):
    a = well.solve(150, n_states=4).states
    b = well.solve(150, n_states=4, method="dense").states
    assert np.allclose(a, b, atol=1e-8)


def test_energy_error_scales_as_h_squared(well):
    """Central differences are second order: the eigenvalue error falls as h^2."""
    study = energy_convergence(well, [50, 100, 200, 400, 800], n_states=5)
    assert np.all(study.orders > 1.9) and np.all(study.orders < 2.1)


def test_leading_error_coefficient(well):
    """E_num/E_exact = 1 - (n pi h / L)^2 / 12 + O(h^4): check the coefficient, not the order."""
    n_pts = 400
    r = well.solve(n_pts, n_states=3)
    h = r.grid.spacing
    for k in (1, 2, 3):
        predicted = (k * np.pi * h / well.length) ** 2 / 12.0
        actual = 1.0 - r.energies[k - 1] / well.analytic_energies(3)[k - 1]
        assert actual == pytest.approx(predicted, rel=1e-2)


def test_energy_level_spacing_grows_as_odd_integers(well):
    r = well.solve(1500, n_states=5)
    e1 = r.energies[0]
    gaps = np.diff(r.energies) / e1
    assert np.allclose(gaps, [3, 5, 7, 9], rtol=2e-3)


def test_si_units_energies_in_joules():
    from quantum_mechanics.constants import JOULE_PER_EV

    w = InfiniteSquareWell(length=1e-9, units=si())  # 1 nm well, electron
    r = w.solve(800, n_states=3)
    assert r.energies[0] / JOULE_PER_EV == pytest.approx(0.3760, rel=2e-3)  # known: 0.376 eV
    assert np.allclose(r.energies, w.analytic_energies(3), rtol=1e-4)


def test_non_hermitian_input_rejected():
    g = Grid1D(0.0, 1.0, 10)
    bad = sp.csr_matrix(np.triu(np.ones((10, 10))))
    with pytest.raises(ValueError):
        solve_lowest(bad, g, n_states=2)


def test_invalid_arguments_rejected():
    g = Grid1D(0.0, 1.0, 10)
    H = build_hamiltonian(g)
    with pytest.raises(ValueError):
        solve_lowest(H, g, n_states=10)
    with pytest.raises(ValueError):
        solve_lowest(H, g, n_states=2, method="magic")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        solve_lowest(H, Grid1D(0.0, 1.0, 11), n_states=2)
