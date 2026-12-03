"""Tests for the spin-1/2 package: Pauli algebra, Bloch sphere, measurement and dynamics."""

from __future__ import annotations

import itertools

import numpy as np
import pytest
import scipy.linalg as la

from quantum_mechanics.constants import ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR
from quantum_mechanics.spin import (
    DOWN,
    IDENTITY,
    PAULI,
    UP,
    bloch_vector,
    eigenstate,
    electron_gyromagnetic_ratio,
    evolve_spin,
    expectation,
    exponential,
    larmor_bloch_vector,
    measure,
    measurement_probabilities,
    normalise,
    pauli_vector,
    precession_hamiltonian,
    precession_propagator,
    rabi_frequency,
    rabi_probability,
    rabi_state,
    rotating_field_hamiltonian,
    rotation,
    spin_operators,
    spin_uncertainty,
    state_from_bloch,
    transition_probability,
)
from quantum_mechanics.units import si

LEVI_CIVITA = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    LEVI_CIVITA[_i, _j, _k] = 1.0
    LEVI_CIVITA[_j, _i, _k] = -1.0


def _random_state(rng: np.random.Generator) -> np.ndarray:
    return normalise(rng.normal(size=2) + 1j * rng.normal(size=2))


# ------------------------------------------------------------------------ Pauli algebra
@pytest.mark.parametrize("sigma", PAULI)
def test_pauli_matrices_are_hermitian_traceless_unitary_with_unit_square(sigma):
    assert np.array_equal(sigma, sigma.conj().T)
    assert np.trace(sigma) == 0
    assert np.allclose(sigma @ sigma, IDENTITY)
    assert np.linalg.det(sigma) == pytest.approx(-1.0)


def test_pauli_product_rule():
    for i, j in itertools.product(range(3), repeat=2):
        rhs = (IDENTITY if i == j else 0 * IDENTITY) + 1j * sum(
            LEVI_CIVITA[i, j, k] * PAULI[k] for k in range(3)
        )
        assert np.allclose(PAULI[i] @ PAULI[j], rhs, atol=1e-15)


def test_commutators_and_anticommutators():
    for i, j in itertools.product(range(3), repeat=2):
        comm = PAULI[i] @ PAULI[j] - PAULI[j] @ PAULI[i]
        assert np.allclose(comm, 2j * sum(LEVI_CIVITA[i, j, k] * PAULI[k] for k in range(3)))
        anti = PAULI[i] @ PAULI[j] + PAULI[j] @ PAULI[i]
        assert np.allclose(anti, 2 * (i == j) * IDENTITY)


def test_spin_operators_obey_the_angular_momentum_algebra():
    units = si()
    sx, sy, sz = spin_operators(units)
    assert np.allclose(sx @ sy - sy @ sx, 1j * units.hbar * sz)
    assert np.allclose(sy @ sz - sz @ sy, 1j * units.hbar * sx)
    assert np.allclose(sz @ sx - sx @ sz, 1j * units.hbar * sy)
    s2 = sx @ sx + sy @ sy + sz @ sz
    assert np.allclose(s2, 0.75 * units.hbar**2 * IDENTITY)  # s(s+1) hbar^2, s = 1/2


def test_pauli_vector_squares_to_one_and_is_normalised():
    n = np.array([2.0, -1.0, 0.5])
    p = pauli_vector(n)
    assert np.allclose(p @ p, IDENTITY)
    assert np.allclose(pauli_vector(3 * n), p)
    with pytest.raises(ValueError):
        pauli_vector((0, 0, 0))
    with pytest.raises(ValueError):
        pauli_vector((1, 0))


# ----------------------------------------------------------------------- states and sphere
def test_z_eigenstates_and_normalisation():
    assert np.allclose(eigenstate((0, 0, 1)), UP)
    assert np.allclose(eigenstate((0, 0, -1)) * np.exp(1j * 0), eigenstate((0, 0, -1)))
    assert abs(np.vdot(eigenstate((0, 0, -1)), DOWN)) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        eigenstate((1, 0, 0), sign=0)
    with pytest.raises(ValueError):
        normalise(np.zeros(2))


@pytest.mark.parametrize("seed", range(5))
def test_eigenstates_of_random_directions(seed):
    rng = np.random.default_rng(seed)
    n = rng.normal(size=3)
    u = n / np.linalg.norm(n)
    for sign in (+1, -1):
        psi = eigenstate(n, sign)
        assert np.linalg.norm(psi) == pytest.approx(1.0)
        assert np.allclose(pauli_vector(n) @ psi, sign * psi, atol=1e-14)
        assert np.allclose(bloch_vector(psi), sign * u, atol=1e-14)


def test_bloch_vector_has_unit_length_and_round_trips():
    rng = np.random.default_rng(11)
    for _ in range(20):
        psi = _random_state(rng)
        s = bloch_vector(psi)
        assert np.linalg.norm(s) == pytest.approx(1.0, abs=1e-14)
        theta, phi = np.arccos(s[2]), np.arctan2(s[1], s[0])
        rebuilt = state_from_bloch(theta, phi)
        assert abs(np.vdot(rebuilt, psi)) ** 2 == pytest.approx(1.0, abs=1e-12)


def test_state_from_bloch_points_where_expected():
    assert np.allclose(bloch_vector(state_from_bloch(0.0, 0.0)), (0, 0, 1))
    assert np.allclose(bloch_vector(state_from_bloch(np.pi, 0.0)), (0, 0, -1), atol=1e-15)
    assert np.allclose(bloch_vector(state_from_bloch(np.pi / 2, 0.0)), (1, 0, 0), atol=1e-15)
    assert np.allclose(bloch_vector(state_from_bloch(np.pi / 2, np.pi / 2)), (0, 1, 0), atol=1e-15)


def test_global_phase_does_not_change_the_bloch_vector():
    psi = state_from_bloch(1.1, 0.4)
    assert np.allclose(bloch_vector(psi), bloch_vector(np.exp(0.7j) * psi))


def test_expectation_values_of_spin_components():
    psi = state_from_bloch(0.8, 1.3)
    s = bloch_vector(psi)
    for k in range(3):
        assert expectation(psi, PAULI[k]) == pytest.approx(s[k])


# ---------------------------------------------------------------------------- measurement
def test_transition_probability_is_cos_squared_of_half_the_angle():
    for alpha in np.linspace(0, np.pi, 9):
        p = transition_probability((0, 0, 1), (np.sin(alpha), 0, np.cos(alpha)))
        assert p == pytest.approx(np.cos(alpha / 2) ** 2)
    assert transition_probability((1, 0, 0), (-1, 0, 0)) == pytest.approx(0.0)


def test_measurement_probabilities_sum_to_one_and_match_born_rule():
    rng = np.random.default_rng(5)
    for _ in range(10):
        psi = _random_state(rng)
        n = rng.normal(size=3)
        p_plus, p_minus = measurement_probabilities(psi, n)
        assert p_plus + p_minus == pytest.approx(1.0, abs=1e-14)
        assert p_plus - p_minus == pytest.approx(bloch_vector(psi) @ (n / np.linalg.norm(n)))


def test_projective_measurement_collapses_and_repeats():
    rng = np.random.default_rng(3)
    psi = state_from_bloch(1.0, 0.5)
    outcome, collapsed = measure(psi, (1, 0, 0), rng)
    assert outcome in (+1, -1)
    # repeating the same measurement gives the same outcome with certainty
    for _ in range(5):
        again, collapsed = measure(collapsed, (1, 0, 0), rng)
        assert again == outcome


def test_measured_frequencies_follow_the_born_rule_within_statistics():
    rng = np.random.default_rng(2024)
    psi = state_from_bloch(np.pi / 3, 0.0)  # P(+z) = cos^2(pi/6) = 0.75
    shots = 20000
    plus = sum(measure(psi, (0, 0, 1), rng)[0] == +1 for _ in range(shots))
    sigma = np.sqrt(0.75 * 0.25 / shots)
    assert abs(plus / shots - 0.75) < 4 * sigma


def test_sequential_stern_gerlach_destroys_the_first_result():
    """z+ then x+ then z: the middle filter makes z+ and z- equally likely again."""
    p_x = measurement_probabilities(UP, (1, 0, 0))[0]
    assert p_x == pytest.approx(0.5)
    p_z_after = measurement_probabilities(eigenstate((1, 0, 0)), (0, 0, 1))
    assert p_z_after[0] == pytest.approx(0.5)
    assert p_z_after[1] == pytest.approx(0.5)


# ---------------------------------------------------------------------------- uncertainty
def test_uncertainty_relations_and_sum_rule_for_pure_states():
    sx, sy, sz = spin_operators()
    for theta, phi in itertools.product(np.linspace(0, np.pi, 9), np.linspace(0, 2 * np.pi, 9)):
        psi = state_from_bloch(theta, phi)
        dx, dy, dz = (spin_uncertainty(psi, s) for s in (sx, sy, sz))
        # Robertson: dSx dSy >= (hbar/2)|<Sz>|, with [Sx,Sy] = i hbar Sz
        assert dx * dy >= 0.5 * abs(expectation(psi, sz)) - 1e-12
        # for a pure state: dSx^2 + dSy^2 + dSz^2 = s(s+1) - |<S>|^2 = 3/4 - 1/4 = 1/2
        assert dx**2 + dy**2 + dz**2 == pytest.approx(0.5, abs=1e-14)


def test_eigenstate_has_zero_uncertainty_along_its_axis():
    sx, _, _ = spin_operators()
    assert spin_uncertainty(eigenstate((1, 0, 0)), sx) == pytest.approx(0.0, abs=1e-7)
    assert spin_uncertainty(UP, sx) == pytest.approx(0.5)  # hbar/2


# ------------------------------------------------------------------------------ rotations
def test_rotation_matches_the_matrix_exponential_and_is_unitary():
    rng = np.random.default_rng(8)
    for _ in range(5):
        axis = rng.normal(size=3)
        angle = float(rng.uniform(0, 6))
        u = rotation(axis, angle)
        assert np.allclose(u @ u.conj().T, IDENTITY, atol=1e-14)
        expected = la.expm(-0.5j * angle * pauli_vector(axis))
        assert np.allclose(u, expected, atol=1e-14)
        assert np.linalg.det(u) == pytest.approx(1.0)


def test_rotation_rotates_the_bloch_vector():
    psi = state_from_bloch(0.9, 0.2)
    s = bloch_vector(psi)
    out = bloch_vector(rotation((0, 0, 1), 1.0) @ psi)
    expected = np.array(
        [s[0] * np.cos(1.0) - s[1] * np.sin(1.0), s[0] * np.sin(1.0) + s[1] * np.cos(1.0), s[2]]
    )
    assert np.allclose(out, expected, atol=1e-14)


def test_two_pi_rotation_is_minus_one_and_four_pi_is_one():
    for axis in ((0, 0, 1), (1, 2, 2), (-1, 0.3, 0.1)):
        assert np.allclose(rotation(axis, 2 * np.pi), -IDENTITY, atol=1e-14)
        assert np.allclose(rotation(axis, 4 * np.pi), IDENTITY, atol=1e-14)
    psi = state_from_bloch(1.0, 0.5)
    rotated = rotation((0, 1, 0), 2 * np.pi) @ psi
    assert np.allclose(rotated, -psi, atol=1e-14)
    assert np.allclose(bloch_vector(rotated), bloch_vector(psi), atol=1e-14)


# ------------------------------------------------------------------------------- precession
def test_precession_propagator_matches_expm():
    for omega in ((0, 0, 1.0), (1.0, 2.0, 3.0), (0.3, -0.2, 0.0)):
        h = precession_hamiltonian(omega)
        for t in (0.1, 1.7, 9.3):
            assert np.allclose(precession_propagator(omega, t), la.expm(-1j * h * t), atol=1e-13)
    assert np.allclose(precession_propagator((0, 0, 0), 5.0), IDENTITY)


def test_larmor_bloch_vector_solves_the_precession_equation():
    omega = np.array([0.3, -0.5, 0.9])
    s0 = bloch_vector(state_from_bloch(0.7, 1.1))
    t, dt = 2.3, 1e-6
    ds = (larmor_bloch_vector(s0, omega, t + dt) - larmor_bloch_vector(s0, omega, t - dt)) / (
        2 * dt
    )
    assert np.allclose(ds, np.cross(omega, larmor_bloch_vector(s0, omega, t)), atol=1e-8)


def test_quantum_precession_equals_the_classical_rotation():
    omega = np.array([0.6, 0.0, 0.8])
    psi0 = state_from_bloch(1.2, 0.3)
    for t in (0.5, 3.0, 11.0):
        quantum = bloch_vector(precession_propagator(omega, t) @ psi0)
        assert np.allclose(quantum, larmor_bloch_vector(bloch_vector(psi0), omega, t), atol=1e-13)


def test_spin_along_the_field_does_not_precess_and_energy_is_conserved():
    omega = (0.0, 0.0, 2.0)
    out = precession_propagator(omega, 3.7) @ UP
    assert abs(out[0]) == pytest.approx(1.0)
    h = precession_hamiltonian(omega)
    psi = state_from_bloch(1.0, 0.0)
    e0 = expectation(psi, h)
    assert expectation(precession_propagator(omega, 2.2) @ psi, h) == pytest.approx(e0)


def test_polar_angle_to_the_field_is_conserved_and_azimuth_advances_at_omega():
    omega = np.array([0.0, 0.0, 1.5])
    psi0 = state_from_bloch(1.0, 0.0)
    s = bloch_vector(precession_propagator(omega, 2.0) @ psi0)
    assert s[2] == pytest.approx(np.cos(1.0))
    assert np.arctan2(s[1], s[0]) == pytest.approx(1.5 * 2.0)


def test_electron_larmor_frequency_in_one_tesla():
    gamma = electron_gyromagnetic_ratio()
    assert gamma == pytest.approx(1.76085963e11, rel=1e-8)  # CODATA 2018 |gamma_e|
    assert gamma / (2 * np.pi) / 1e9 == pytest.approx(28.0249, abs=1e-4)  # GHz per tesla
    assert gamma == pytest.approx(2.00231930436256 * ELEMENTARY_CHARGE / (2 * ELECTRON_MASS))


def test_si_units_precession_period():
    units = si()
    omega = electron_gyromagnetic_ratio() * 0.5  # 0.5 T along z
    h = precession_hamiltonian((0, 0, omega), units)
    # splitting between the two levels is hbar omega
    assert np.diff(np.sort(np.diag(h).real))[0] == pytest.approx(HBAR * omega, rel=1e-12)
    period = 2 * np.pi / omega
    psi0 = state_from_bloch(np.pi / 2, 0.0)
    traj = evolve_spin(h, psi0, period, 100, units=units)
    assert np.allclose(traj.bloch[-1], traj.bloch[0], atol=1e-12)
    assert np.allclose(traj.bloch[25], (0, 1, 0), atol=1e-12)  # quarter period: x -> y


# ---------------------------------------------------------------------------------- Rabi
def test_exponential_matches_expm_for_general_hermitian_matrices():
    rng = np.random.default_rng(4)
    for _ in range(10):
        a = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        h = a + a.conj().T
        assert np.allclose(exponential(h, 0.37, 1.3), la.expm(-1j * h * 0.37 / 1.3), atol=1e-13)
    assert np.allclose(exponential(np.zeros((2, 2), dtype=complex), 1.0), IDENTITY)
    assert np.allclose(exponential(2.0 * IDENTITY, 1.0), np.exp(-2j) * IDENTITY)


def test_rabi_formula_limits():
    assert rabi_frequency(0.4, 0.3) == pytest.approx(0.5)
    t = np.linspace(0, 30, 7)
    assert np.allclose(rabi_probability(t, 0.0, 0.3), np.sin(0.15 * t) ** 2)
    # maximum flip probability omega1^2 / (Delta^2 + omega1^2)
    assert np.max(rabi_probability(np.linspace(0, 100, 5001), 0.3, 0.3)) == pytest.approx(
        0.5, abs=1e-4
    )
    assert np.all(rabi_probability(t, 0.0, 0.0) == 0)


def test_exact_rotating_frame_solution_satisfies_the_schrodinger_equation():
    w0, w1, wd = 2.0, 0.3, 1.8
    ham = rotating_field_hamiltonian(w0, w1, wd)
    t, dt = 3.1, 1e-6
    psi = rabi_state(t, w0, w1, wd)
    dpsi = (rabi_state(t + dt, w0, w1, wd) - rabi_state(t - dt, w0, w1, wd)) / (2 * dt)
    assert np.allclose(1j * dpsi, ham(t) @ psi, atol=1e-8)
    assert np.linalg.norm(psi) == pytest.approx(1.0)


def test_rabi_probability_agrees_with_the_exact_state():
    w0, w1, wd = 2.0, 0.3, 1.7
    for t in (1.0, 5.0, 17.0):
        flipped = abs(rabi_state(t, w0, w1, wd)[1]) ** 2
        assert flipped == pytest.approx(float(rabi_probability(t, w0 - wd, w1)), abs=1e-13)


def test_pi_pulse_on_resonance_flips_the_spin():
    w1 = 0.3
    traj = evolve_spin(rotating_field_hamiltonian(2.0, w1, 2.0), UP, np.pi / w1, 400)
    assert abs(traj.states[-1][1]) ** 2 == pytest.approx(1.0, abs=1e-9)
    assert np.allclose(traj.bloch[-1], (0, 0, -1), atol=1e-6)


# ---------------------------------------------------------------------------- integrators
@pytest.fixture(scope="module")
def rabi_errors():
    w0, w1, wd, t_end = 2.0, 0.3, 1.8, 20.0
    ham = rotating_field_hamiltonian(w0, w1, wd)
    exact = rabi_state(t_end, w0, w1, wd)
    out = {}
    for method in ("midpoint", "magnus4"):
        errs = [
            np.max(np.abs(evolve_spin(ham, UP, t_end, n, method).states[-1] - exact))
            for n in (100, 200, 400)
        ]
        out[method] = np.array(errs)
    return out


def test_midpoint_exponential_is_second_order(rabi_errors):
    ratios = rabi_errors["midpoint"][:-1] / rabi_errors["midpoint"][1:]
    assert np.all(np.abs(np.log2(ratios) - 2.0) < 0.05), ratios


def test_magnus_fourth_order(rabi_errors):
    ratios = rabi_errors["magnus4"][:-1] / rabi_errors["magnus4"][1:]
    assert np.all(np.abs(np.log2(ratios) - 4.0) < 0.05), ratios
    assert rabi_errors["magnus4"][-1] < 1e-6


def test_integrators_conserve_the_norm_for_a_time_dependent_hamiltonian():
    ham = rotating_field_hamiltonian(2.0, 0.3, 1.8)
    for method in ("midpoint", "magnus4"):
        traj = evolve_spin(ham, UP, 50.0, 100, method)  # a coarse step
        assert traj.norm_error < 1e-13
        assert np.allclose(np.linalg.norm(traj.bloch, axis=1), 1.0, atol=1e-13)


def test_constant_matrix_hamiltonian_and_function_agree():
    h = precession_hamiltonian((0.2, -0.4, 0.9))
    a = evolve_spin(h, UP, 5.0, 50)
    b = evolve_spin(lambda _t: h, UP, 5.0, 50)
    assert np.allclose(a.states, b.states)
    assert np.allclose(a.states[-1], precession_propagator((0.2, -0.4, 0.9), 5.0) @ UP, atol=1e-13)


def test_evolve_spin_validates_input():
    h = precession_hamiltonian((0, 0, 1.0))
    with pytest.raises(ValueError):
        evolve_spin(h, UP, 1.0, 0)
    with pytest.raises(ValueError):
        evolve_spin(h, UP, -1.0, 10)
    with pytest.raises(ValueError):
        evolve_spin(h, UP, 1.0, 10, method="euler")
    with pytest.raises(ValueError):
        precession_hamiltonian((1.0, 2.0))


def test_larmor_precession_of_a_spin_in_a_static_field_via_the_integrator():
    omega = np.array([0.6, 0.0, 0.8])
    psi0 = eigenstate((1, 0, 0))
    traj = evolve_spin(precession_hamiltonian(omega), psi0, 4 * np.pi, 300)
    exact = np.array([larmor_bloch_vector(bloch_vector(psi0), omega, t) for t in traj.times])
    assert np.max(np.abs(traj.bloch - exact)) < 1e-12
