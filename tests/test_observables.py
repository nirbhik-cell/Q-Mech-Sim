import numpy as np
import pytest

from quantum_mechanics.numerical.hamiltonian import build_hamiltonian
from quantum_mechanics.observables import (
    expectation,
    mean_momentum,
    mean_momentum_squared,
    mean_position,
    uncertainties,
)
from quantum_mechanics.systems import InfiniteSquareWell
from quantum_mechanics.units import si

N = 2000


@pytest.fixture(scope="module")
def solved():
    w = InfiniteSquareWell(length=1.0)
    return w, w.solve(N, n_states=4)


def test_mean_position_is_box_centre(solved):
    w, r = solved
    for k in range(4):
        assert mean_position(r.states[:, k], r.grid.x, r.grid.spacing) == pytest.approx(
            0.5, abs=1e-10
        )


def test_mean_momentum_zero_for_real_eigenstates(solved):
    _, r = solved
    for k in range(4):
        assert mean_momentum(r.states[:, k], r.grid.spacing) == pytest.approx(0.0, abs=1e-9)


def test_energy_expectation_equals_eigenvalue(solved):
    w, r = solved
    H = build_hamiltonian(r.grid)
    for k in range(4):
        e = expectation(r.states[:, k], H, r.grid.spacing)
        assert e.real == pytest.approx(r.energies[k], rel=1e-9)
        assert abs(e.imag) < 1e-12


def test_p_squared_is_twice_mass_times_energy(solved):
    _, r = solved
    for k in range(4):
        p2 = mean_momentum_squared(r.states[:, k], r.grid.spacing)
        assert p2 == pytest.approx(2.0 * r.energies[k], rel=1e-9)


def test_uncertainties_match_exact_values(solved):
    w, r = solved
    for k in range(4):
        u = uncertainties(r.states[:, k], r.grid.x, r.grid.spacing)
        n = k + 1
        assert u.delta_x == pytest.approx(w.exact_position_uncertainty(n), rel=1e-5)
        assert u.delta_p == pytest.approx(w.exact_momentum_uncertainty(n), rel=1e-5)


def test_heisenberg_inequality_holds(solved):
    _, r = solved
    for k in range(4):
        u = uncertainties(r.states[:, k], r.grid.x, r.grid.spacing)
        assert u.product_over_minimum >= 1.0


def test_ground_state_product_value(solved):
    """For n = 1 the product is (hbar/2) * sqrt(pi^2/3 - 2) ~ 1.136 * hbar/2."""
    _, r = solved
    u = uncertainties(r.states[:, 0], r.grid.x, r.grid.spacing)
    assert u.product_over_minimum == pytest.approx(np.sqrt(np.pi**2 / 3 - 2), rel=1e-4)


def test_uncertainty_in_si_units_scales_with_hbar():
    w = InfiniteSquareWell(length=1e-9, units=si())
    r = w.solve(1000, n_states=1)
    u = uncertainties(r.states[:, 0], r.grid.x, r.grid.spacing, w.units)
    assert u.product_over_minimum == pytest.approx(np.sqrt(np.pi**2 / 3 - 2), rel=1e-3)
