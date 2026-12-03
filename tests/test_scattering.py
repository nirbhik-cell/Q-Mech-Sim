"""Phase 4: stationary scattering and tunnelling, checked against closed forms and each other."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.scattering import (
    LayeredPotential,
    discrete_wavenumber,
    double_barrier,
    poschl_teller_transmission,
    rectangular_barrier,
    rectangular_barrier_transmission,
    scatter,
    scatter_on_grid,
    step_transmission,
    superlattice,
    transmission,
    transmission_spectrum,
    wkb_transmission,
)
from quantum_mechanics.systems import FiniteSquareWell


# --- transfer matrix against closed forms -----------------------------------------------------
@pytest.mark.parametrize("energy", [0.05, 0.3, 0.98, 1.5, 1.999, 2.5, 3.7, 6.0, 20.0])
def test_rectangular_barrier_matches_closed_form(energy):
    got = transmission(energy, rectangular_barrier(2.0, 1.0))[0]
    assert got == pytest.approx(rectangular_barrier_transmission(energy, 2.0, 1.0)[0], abs=1e-12)


def test_barrier_at_exactly_the_top():
    got = transmission(2.0, rectangular_barrier(2.0, 1.0))[0]
    assert got == pytest.approx(1.0 / (1.0 + 2.0 * 1.0 / 2.0), abs=1e-8)  # 1/(1 + m V0 a^2/2)


def test_transmission_plus_reflection_is_one_for_a_random_stack():
    rng = np.random.default_rng(3)
    stack = LayeredPotential(
        tuple(rng.uniform(0.2, 1.5, 6)), tuple(rng.uniform(-2.0, 9.0, 6)), 0.0, 0.0
    )
    energies = np.linspace(0.1, 15.0, 300)
    s = scatter(energies, stack)
    np.testing.assert_allclose(s.transmission + s.reflection, 1.0, atol=1e-11)
    assert np.all(s.transmission >= 0) and np.all(s.transmission <= 1 + 1e-12)


def test_unitarity_with_different_leads():
    stack = LayeredPotential((0.7, 0.4), (3.0, 1.0), left_height=0.0, right_height=1.5)
    s = scatter(np.linspace(1.6, 9.0, 80), stack)
    np.testing.assert_allclose(s.transmission + s.reflection, 1.0, atol=1e-11)


def test_reciprocity_transmission_is_the_same_from_either_side():
    rng = np.random.default_rng(8)
    stack = LayeredPotential(tuple(rng.uniform(0.3, 1.0, 5)), tuple(rng.uniform(0, 8, 5)))
    energies = np.linspace(0.2, 12.0, 120)
    np.testing.assert_allclose(
        transmission(energies, stack), transmission(energies, stack.reversed()), atol=1e-12
    )


def test_single_step_with_flux_normalisation():
    """A vanishing layer between leads at 0 and V0 is a step: T = 4 k1 k2 / (k1 + k2)^2."""
    stack = LayeredPotential((1e-9,), (0.0,), left_height=0.0, right_height=1.5)
    energies = np.array([1.6, 2.0, 4.0, 10.0])
    np.testing.assert_allclose(
        transmission(energies, stack), step_transmission(energies, 1.5), atol=1e-9
    )


def test_zero_barrier_is_fully_transparent():
    np.testing.assert_allclose(
        transmission(np.array([0.3, 1.0, 4.0]), rectangular_barrier(0.0, 2.0)), 1.0
    )


def test_above_barrier_resonances_have_unit_transmission():
    """q a = n pi makes the two reflections cancel."""
    v0, a = 2.0, 1.0
    for n in (1, 2, 3, 4):
        q = n * np.pi / a
        energy = v0 + q**2 / 2.0
        assert transmission(energy, rectangular_barrier(v0, a))[0] == pytest.approx(1.0, abs=1e-12)


def test_thick_barrier_asymptotics_and_exponential_width_dependence():
    v0, e = 5.0, 1.0
    kappa = np.sqrt(2 * (v0 - e))
    widths = np.array([2.0, 2.5, 3.0, 3.5])
    t = np.array([transmission(e, rectangular_barrier(v0, a))[0] for a in widths])
    slope = np.polyfit(widths, np.log(t), 1)[0]
    assert slope == pytest.approx(-2 * kappa, rel=1e-4)
    prefactor = 16 * e * (v0 - e) / v0**2
    assert t[-1] == pytest.approx(prefactor * np.exp(-2 * kappa * widths[-1]), rel=1e-3)


def test_poschl_teller_exact_formula_against_a_fine_staircase():
    """Independent check of the closed form: 4000 midpoint-sampled layers of V0 / cosh^2."""
    v0, alpha = 5.0, 1.0
    edges = np.linspace(-12.0, 12.0, 4001)
    mid = 0.5 * (edges[1:] + edges[:-1])
    stair = LayeredPotential(
        tuple(np.diff(edges)), tuple(v0 / np.cosh(alpha * mid) ** 2), x0=float(edges[0])
    )
    energies = np.array([0.5, 1.0, 2.5, 4.0, 5.0, 7.0])
    np.testing.assert_allclose(
        poschl_teller_transmission(energies, v0, alpha), transmission(energies, stair), atol=2e-5
    )


def test_poschl_teller_both_branches_are_continuous_at_s_equal_one():
    alpha = 1.0
    v_at_one = alpha**2 / 8.0  # s = 8 m V0 / (hbar^2 alpha^2) = 1
    e = np.array([0.1, 0.5, 2.0])
    lo = poschl_teller_transmission(e, v_at_one * (1 - 1e-9), alpha)
    hi = poschl_teller_transmission(e, v_at_one * (1 + 1e-9), alpha)
    np.testing.assert_allclose(lo, hi, rtol=1e-6)


def test_wkb_tracks_the_exponential_but_misses_the_prefactor():
    v0, alpha = 5.0, 1.0
    x = np.linspace(-15, 15, 60001)
    v = v0 / np.cosh(alpha * x) ** 2
    energies = np.array([0.2, 0.5, 1.0, 2.0])
    exact = poschl_teller_transmission(energies, v0, alpha)
    ratio = np.array([wkb_transmission(e, x, v) for e in energies]) / exact
    assert np.all((ratio > 0.7) & (ratio < 0.9))  # WKB is ~20% low over 4 decades of T
    assert np.ptp(ratio) < 0.05


# --- input validation -------------------------------------------------------------------------
def test_energy_below_lead_is_rejected():
    with pytest.raises(ValueError, match="exceed the lead"):
        scatter(-0.1, rectangular_barrier(1.0, 1.0))
    with pytest.raises(ValueError, match="exceed the lead"):
        scatter(1.0, LayeredPotential((1.0,), (3.0,), right_height=2.0))


def test_too_opaque_stack_is_rejected_not_silently_wrong():
    with pytest.raises(ValueError, match="too opaque"):
        scatter(1.0, rectangular_barrier(50.0, 100.0))


@pytest.mark.parametrize(
    "args", [((), ()), ((1.0, 2.0), (1.0,)), ((0.0,), (1.0,)), ((-1.0,), (1.0,))]
)
def test_layer_validation(args):
    with pytest.raises(ValueError):
        LayeredPotential(*args)


def test_layer_geometry_and_sampling():
    stack = LayeredPotential((1.0, 2.0), (3.0, 5.0), x0=1.0)
    np.testing.assert_allclose(stack.edges, [1.0, 2.0, 4.0])
    np.testing.assert_allclose(stack.potential(np.array([0.5, 1.5, 3.0, 4.5])), [0, 3, 5, 0])


# --- resonant tunnelling and superlattices -----------------------------------------------------
def test_double_barrier_resonances_sit_on_the_finite_well_levels():
    """Barriers of height V0 around a well of width 2a: T peaks near the Phase 3 bound states,
    measured from the well floor, and the peak value is exactly 1 for a symmetric structure."""
    well = FiniteSquareWell(half_width=1.0, depth=50.0)
    expected = well.analytic_energies(6) + 50.0
    stack = double_barrier(50.0, 0.5, 2.0)
    for e0 in expected:
        w = 2e-3 * e0
        peak = minimize_scalar(
            lambda e: -transmission(e, stack)[0],
            bounds=(e0 - w, e0 + w),
            method="bounded",
            options={"xatol": 1e-13},
        )
        assert -peak.fun == pytest.approx(1.0, abs=1e-6)
        assert peak.x == pytest.approx(e0, rel=1e-3)


def test_resonance_shift_decays_exponentially_with_barrier_thickness():
    """The quasi-bound level approaches the finite-well bound state as exp(-2 kappa b)."""
    well = FiniteSquareWell(half_width=1.0, depth=50.0)
    e0 = well.analytic_energies(1)[0] + 50.0
    kappa = well.decay_constant(1)
    shifts = []
    for b in (0.4, 0.5, 0.6):
        stack = double_barrier(50.0, b, 2.0)
        res = minimize_scalar(
            lambda e, s=stack: -transmission(e, s)[0],
            bounds=(e0 - 2e-3, e0 + 2e-3),
            method="bounded",
            options={"xatol": 1e-13},
        )
        shifts.append(res.x - e0)
    assert all(s < 0 for s in shifts)  # coupling to the continuum lowers the level
    expected_ratio = np.exp(2 * kappa * 0.1)
    assert shifts[0] / shifts[1] == pytest.approx(expected_ratio, rel=0.05)
    assert shifts[1] / shifts[2] == pytest.approx(expected_ratio, rel=0.05)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_superlattice_minibands_hold_n_minus_one_resonances(n):
    """N barriers enclose N - 1 coupled wells, so each miniband contains N - 1 unit peaks."""
    stack = superlattice(n, 20.0, 0.5, 1.5)
    for lo, hi in ((5.3, 6.5), (11.0, 14.5)):
        energies = np.linspace(lo, hi, 150001)
        t = transmission(energies, stack)
        peaks, _ = find_peaks(t, height=0.99)
        assert len(peaks) == n - 1


# --- finite-difference scattering --------------------------------------------------------------
def test_discrete_wavenumber_satisfies_the_lattice_dispersion():
    h, energy = 0.01, 3.0
    q = discrete_wavenumber(energy, h, units=__import__("quantum_mechanics").units.DIMENSIONLESS)
    assert (1.0 - np.cos(q * h)) / h**2 == pytest.approx(energy, rel=1e-12)
    assert q == pytest.approx(np.sqrt(2 * energy), rel=1e-4)  # continuum value, O(h^2) apart


def test_energy_outside_the_lattice_band_is_rejected():
    grid = Grid1D(0.0, 1.0, 9)  # h = 0.1, band top 2/h^2 = 200
    with pytest.raises(ValueError, match="band"):
        scatter_on_grid(grid, np.zeros(9), 250.0)


def test_free_particle_is_perfectly_transmitted():
    """The discrete transparent boundaries do not reflect: R = 0 and T = 1 to rounding."""
    grid = Grid1D(0.0, 5.0, 499)
    out = scatter_on_grid(grid, np.zeros(499), 2.7)
    assert out.transmission == pytest.approx(1.0, abs=1e-12)
    assert out.reflection == pytest.approx(0.0, abs=1e-12)


def test_grid_scattering_conserves_probability():
    grid = Grid1D(-12.0, 12.0, 2400)
    v = 4.0 / np.cosh(grid.x) ** 2
    for e in (0.3, 2.0, 6.0):
        out = scatter_on_grid(grid, v, e)
        assert out.transmission + out.reflection == pytest.approx(1.0, abs=1e-11)


def test_grid_scattering_is_second_order_against_the_transfer_matrix():
    """Barrier edges on grid points at every refinement (h = 1/m, box [0, 5], edges at 2 and 3)."""
    stack = LayeredPotential((1.0,), (2.0,), x0=2.0)
    energies = np.array([0.98, 1.5, 3.0])
    reference = transmission(energies, stack)
    errors = []
    for m in (10, 20, 40, 80):
        grid = Grid1D(0.0, 5.0, 5 * m - 1)
        v = stack.averaged_on(grid)
        errors.append(
            [
                scatter_on_grid(grid, v, float(e)).transmission - r
                for e, r in zip(energies, reference, strict=True)
            ]
        )
    errors = np.abs(np.array(errors))
    ratios = errors[:-1] / errors[1:]
    assert np.all(ratios > 3.7) and np.all(ratios < 4.3)
    assert np.all(errors[-1] < 1e-4)


def test_grid_scattering_is_second_order_against_the_exact_smooth_barrier():
    v0, alpha = 5.0, 1.0
    energies = (1.0, 4.0, 7.0)
    errors = []
    for n in (400, 800, 1600, 3200):
        grid = Grid1D(-12.0, 12.0, n)
        v = v0 / np.cosh(alpha * grid.x) ** 2
        errors.append(
            [
                scatter_on_grid(grid, v, e).transmission
                - poschl_teller_transmission(e, v0, alpha)[0]
                for e in energies
            ]
        )
    errors = np.abs(np.array(errors))
    ratios = errors[:-1] / errors[1:]
    assert np.all(ratios > 3.8) and np.all(ratios < 4.2)


def test_grid_and_transfer_matrix_agree_for_a_double_barrier():
    stack = LayeredPotential((0.5, 2.0, 0.5), (50.0, 0.0, 50.0), x0=2.0)
    grid = Grid1D(0.0, 7.0, 7 * 400 - 1)  # h = 1/400, edges at 2, 2.5, 4.5, 5 on grid points
    v = stack.averaged_on(grid)
    energies = np.array([0.5, 2.0, 7.0, 20.0])
    np.testing.assert_allclose(
        transmission_spectrum(grid, v, energies), transmission(energies, stack), atol=2e-3
    )


@pytest.mark.parametrize(
    "potential, message",
    [(np.ones(9), "vanish"), (np.zeros(5), "one value per")],
)
def test_grid_scattering_input_validation(potential, message):
    with pytest.raises(ValueError, match=message):
        scatter_on_grid(Grid1D(0.0, 1.0, 9), potential, 1.0)


def test_cell_average_conserves_the_integral_of_the_potential():
    stack = LayeredPotential((0.37, 1.12), (3.0, 5.0), x0=1.234)
    grid = Grid1D(0.0, 5.0, 777)
    assert np.sum(stack.averaged_on(grid)) * grid.spacing == pytest.approx(
        0.37 * 3.0 + 1.12 * 5.0, rel=1e-12
    )


def test_density_left_of_the_barrier_oscillates_between_one_plus_and_minus_root_r_squared():
    """Incident plus reflected wave: |psi|^2 ranges over [(1 - sqrt R)^2, (1 + sqrt R)^2]. This
    checks the wavefunction from the grid solver, not only the transmission coefficient."""
    stack = LayeredPotential((1.0,), (2.0,), x0=6.0)
    grid = Grid1D(0.0, 12.0, 12 * 100 - 1)
    out = scatter_on_grid(grid, stack.averaged_on(grid), 0.98)
    left = np.abs(out.wavefunction[: 5 * 100]) ** 2  # x < 5: well clear of the barrier
    root_r = np.sqrt(out.reflection)
    assert left.max() == pytest.approx((1 + root_r) ** 2, rel=1e-3)
    assert left.min() == pytest.approx((1 - root_r) ** 2, abs=2e-3)
    assert abs(out.wavefunction[-1]) ** 2 == pytest.approx(out.transmission, rel=1e-10)
