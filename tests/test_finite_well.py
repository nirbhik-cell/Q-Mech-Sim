"""Phase 3: the finite square well, checked against its transcendental equations and limits."""

from __future__ import annotations

import numpy as np
import pytest

from quantum_mechanics.constants import ELECTRON_MASS, ELEMENTARY_CHARGE
from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.systems import FiniteSquareWell
from quantum_mechanics.units import si


@pytest.fixture(scope="module")
def well() -> FiniteSquareWell:
    return FiniteSquareWell(half_width=1.0, depth=50.0)  # z0 = 10, seven bound states


# --- exact solution --------------------------------------------------------------------------
def test_parameters(well):
    assert well.z0 == pytest.approx(10.0)
    assert well.n_bound == 7  # ceil(2 z0 / pi) = ceil(6.37)


def test_roots_satisfy_matching_conditions(well):
    roots = well._solve_roots()
    for i, z in enumerate(roots):
        w = np.sqrt(well.z0**2 - z**2)
        if i % 2 == 0:  # even parity: z tan z = w
            assert z * np.tan(z) == pytest.approx(w, rel=1e-9)
        else:  # odd parity: -z cot z = w
            assert -z / np.tan(z) == pytest.approx(w, rel=1e-9)


def test_root_k_lies_in_the_k_th_half_pi_interval(well):
    roots = well._solve_roots()
    for n, z in enumerate(roots, start=1):
        assert (n - 1) * np.pi / 2 < z < min(n * np.pi / 2, well.z0)


def test_energies_are_bound_and_ascending(well):
    e = well.analytic_energies(well.n_bound)
    assert np.all(np.diff(e) > 0)
    assert e[0] > -well.depth
    assert e[-1] < 0


def test_too_many_states_rejected(well):
    with pytest.raises(ValueError, match="only 7 bound"):
        well.analytic_energies(8)


@pytest.mark.parametrize("z0, expected", [(0.05, 1), (1.5, 1), (1.6, 2), (4.7, 3), (4.8, 4)])
def test_bound_state_count_jumps_at_multiples_of_half_pi(z0, expected):
    w = FiniteSquareWell(half_width=1.0, depth=z0**2 / 2.0)
    assert w.n_bound == expected
    assert len(w._solve_roots()) == expected


def test_at_least_one_bound_state_however_weak():
    w = FiniteSquareWell(half_width=0.1, depth=1e-3)
    assert w.n_bound == 1
    assert -w.depth < w.analytic_energies(1)[0] < 0


def test_wavefunctions_are_normalised(well):
    x = np.linspace(-well.box_half_width * 2, well.box_half_width * 2, 400001)
    for n in range(1, well.n_bound + 1):
        psi = well.analytic_wavefunction(n, x)
        assert np.trapezoid(psi**2, x) == pytest.approx(1.0, abs=1e-9)


def test_wavefunctions_have_definite_parity_and_correct_nodes(well):
    x = np.linspace(-4, 4, 80000)  # symmetric, and avoids x = 0 exactly (a zero would hide a node)
    for n in range(1, well.n_bound + 1):
        psi = well.analytic_wavefunction(n, x)
        sign = 1 if n % 2 == 1 else -1
        np.testing.assert_allclose(psi[::-1], sign * psi, atol=1e-12)
        nodes = np.count_nonzero(np.sign(psi[:-1]) * np.sign(psi[1:]) < 0)
        assert nodes == n - 1


def test_psi_and_derivative_continuous_at_the_edges(well):
    a = well.half_width
    eps = 1e-6
    for n in range(1, well.n_bound + 1):
        for edge in (-a, a):
            left = well.analytic_wavefunction(n, np.array([edge - eps, edge - 2 * eps]))
            right = well.analytic_wavefunction(n, np.array([edge + eps, edge + 2 * eps]))
            assert left[0] == pytest.approx(right[0], abs=1e-5)
            assert (left[0] - left[1]) / eps == pytest.approx((right[1] - right[0]) / eps, abs=1e-3)


def test_hellmann_feynman_links_energy_slope_to_probability_inside(well):
    """dE_n/dV0 = <dH/dV0> = -P(inside). Tests energies and the closed-form P together."""
    dv = 1e-4
    up = FiniteSquareWell(half_width=1.0, depth=50.0 + dv)
    dn = FiniteSquareWell(half_width=1.0, depth=50.0 - dv)
    for n in range(1, 8):
        slope = (up.analytic_energies(n)[n - 1] - dn.analytic_energies(n)[n - 1]) / (2 * dv)
        assert slope == pytest.approx(-(1.0 - well.probability_outside(n)), abs=1e-6)


def test_outside_probability_grows_with_energy(well):
    p = [well.probability_outside(n) for n in range(1, 8)]
    assert np.all(np.diff(p) > 0)


def test_penetration_depth(well):
    for n in (1, 4):
        kappa = well.decay_constant(n)
        assert well.penetration_depth(n) == pytest.approx(1 / kappa)
        e = well.analytic_energies(n)[n - 1]
        assert kappa == pytest.approx(np.sqrt(-2 * e))


# --- limits ----------------------------------------------------------------------------------
def test_infinite_well_limit():
    """E_n + V0 -> n^2 pi^2 hbar^2/(8 m a^2) from below as V0 grows; the leading correction is
    E/E_inf = 1 - 2/z0 for the ground state (the box acts as if it were 1/kappa wider)."""
    ratios = []
    for z0 in (10.0, 30.0, 100.0, 300.0):
        w = FiniteSquareWell(half_width=1.0, depth=z0**2 / 2.0)
        e1 = w.analytic_energies(1)[0] + w.depth
        ratios.append(e1 / w.infinite_well_energies(1)[0])
    assert np.all(np.diff(ratios) > 0)
    assert all(r < 1 for r in ratios)
    assert ratios[2] == pytest.approx(1 - 2 / 100.0, abs=1e-3)
    assert ratios[3] == pytest.approx(1.0, abs=1e-2)


def test_weak_well_limit_is_the_delta_function_binding_energy():
    """For z0 << 1 the well is a delta potential of strength 2aV0: E = -2 m a^2 V0^2/hbar^2."""
    z0 = 0.05
    a, v0 = 1.0, z0**2 / 2.0
    w = FiniteSquareWell(half_width=a, depth=v0)
    assert w.analytic_energies(1)[0] / (-2.0 * a**2 * v0**2) == pytest.approx(1.0, abs=2e-2)


# --- numerical solution ----------------------------------------------------------------------
def test_numerical_energies_match_exact(well):
    result = well.solve(3200, n_states=well.n_bound)
    assert np.max(well.relative_energy_errors(result)[:6]) < 1e-3
    # the lowest states are accurate to about 1e-5
    assert well.relative_energy_errors(result)[0] < 1e-4


def test_cell_average_preserves_depth_and_edges(well):
    grid = well.make_grid(1000)
    v = well.grid_potential(grid)
    assert v.min() == pytest.approx(-well.depth)
    assert v.max() == 0.0
    # integrated potential = -V0 * 2a regardless of where the edges fall between grid points
    assert np.sum(v) * grid.spacing == pytest.approx(-well.depth * 2 * well.half_width, rel=1e-12)


def test_convergence_is_second_order_when_the_edge_sits_on_a_grid_point():
    """Box 6a and N + 1 = 12 m put the edge x = a on a grid point at every refinement, so the
    cell-average error coefficient is the same on every grid and the slope is clean."""
    w = FiniteSquareWell(half_width=1.0, depth=50.0, box_half_width=6.0)
    study = energy_convergence(w, [12 * m - 1 for m in (50, 100, 200, 400)], n_states=5)
    assert np.all(study.orders > 1.9)
    assert np.all(study.orders < 2.1)


@pytest.mark.parametrize("n_points", [1600, 3200, 6400])
def test_error_is_bounded_by_h_squared_for_any_edge_alignment(well, n_points):
    """With arbitrary N the coefficient of h^2 depends on where the edge falls inside a cell, so
    fitted slopes wander between about 1.5 and 2, but the error never exceeds ~h^2."""
    result = well.solve(n_points, n_states=4)
    h = result.grid.spacing
    assert np.max(well.relative_energy_errors(result)) < 1.0 * (h / well.half_width) ** 2


def test_numerical_states_resemble_exact_and_are_orthonormal(well):
    result = well.solve(3200, n_states=well.n_bound)
    gram = result.states.T @ result.states * result.grid.spacing
    assert np.max(np.abs(gram - np.eye(result.n_states))) < 1e-10
    assert np.max(well.eigenfunction_errors(result)[:4]) < 5e-3


def test_numerical_probability_outside_matches_closed_form(well):
    result = well.solve(6400, n_states=4)
    x = result.grid.x
    outside = np.abs(x) > well.half_width
    for k in range(4):
        p = np.sum(result.states[outside, k] ** 2) * result.grid.spacing
        assert p == pytest.approx(well.probability_outside(k + 1), abs=2e-3)


def test_default_box_makes_truncation_error_negligible():
    w = FiniteSquareWell(half_width=1.0, depth=50.0)
    wide = FiniteSquareWell(half_width=1.0, depth=50.0, box_half_width=1.5 * w.box_half_width)
    # same grid spacing in both boxes so only the box differs
    n_small = 2000
    n_wide = int(round(n_small * 1.5))
    e_small = w.solve(n_small, n_states=w.n_bound).energies
    e_wide = wide.solve(n_wide, n_states=w.n_bound).energies
    assert np.max(np.abs(e_small - e_wide) / np.abs(e_wide)) < 5e-4  # dominated by h, not the box


def test_si_units_electron_in_a_ten_electronvolt_well():
    a, v0 = 0.5e-9, 10.0 * ELEMENTARY_CHARGE
    w = FiniteSquareWell(half_width=a, depth=v0, units=si(ELECTRON_MASS))
    assert w.z0 == pytest.approx(8.10, abs=0.01)
    assert w.n_bound == 6
    result = w.solve(3000, n_states=3)
    assert np.max(w.relative_energy_errors(result)) < 1e-3
    ground_above_floor_ev = (w.analytic_energies(1)[0] + v0) / ELEMENTARY_CHARGE
    infinite_ev = w.infinite_well_energies(1)[0] / ELEMENTARY_CHARGE
    assert infinite_ev == pytest.approx(0.376, abs=1e-3)  # 1 nm infinite well
    assert 0.0 < ground_above_floor_ev < infinite_ev  # the well is "softer" than the box


# --- validation ------------------------------------------------------------------------------
@pytest.mark.parametrize("kwargs", [{"half_width": 0}, {"depth": -1}, {"box_half_width": 0.5}])
def test_invalid_arguments_rejected(kwargs):
    with pytest.raises(ValueError):
        FiniteSquareWell(**kwargs)


def test_wavefunction_index_validated(well):
    with pytest.raises(ValueError):
        well.analytic_wavefunction(0, np.array([0.0]))
    with pytest.raises(ValueError):
        well.analytic_wavefunction(8, np.array([0.0]))
