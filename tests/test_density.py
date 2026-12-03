"""Density matrices, quantum channels, the Lindblad equation and the spin environment."""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from quantum_mechanics.density import (
    SIGMA_MINUS,
    Channel,
    amplitude_damping,
    bell_state,
    bit_flip,
    bloch_equations,
    bloch_map,
    bloch_solution,
    bloch_vector_from_rho,
    concurrence,
    decoherence_factor,
    density_matrix,
    dephasing,
    depolarizing,
    entanglement_entropy,
    evolve_density,
    evolve_density_series,
    fidelity,
    identity_channel,
    is_density_matrix,
    joint_state,
    lindbladian,
    maximally_mixed,
    mixture,
    partial_trace,
    purity,
    reduced_system_state,
    relaxation_jumps,
    rho_from_bloch,
    steady_state,
    tensor,
    trace_distance,
    unvectorise,
    validity_defects,
    vectorise,
    von_neumann_entropy,
)
from quantum_mechanics.spin import PAULI

SX, SY, SZ = PAULI
UP = np.array([1, 0], dtype=complex)
DOWN = np.array([0, 1], dtype=complex)
PLUS = np.array([1, 1], dtype=complex) / np.sqrt(2)


def random_rho(rng, dim=2):
    a = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    rho = a @ a.conj().T
    return rho / np.trace(rho)


def random_ket(rng, dim):
    v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    return v / np.linalg.norm(v)


@pytest.fixture
def rng():
    return np.random.default_rng(7)


# --- density matrices -------------------------------------------------------


def test_pure_state_is_a_projector(rng):
    rho = density_matrix(random_ket(rng, 4))
    assert is_density_matrix(rho)
    np.testing.assert_allclose(rho @ rho, rho, atol=1e-12)
    assert purity(rho) == pytest.approx(1.0)
    assert von_neumann_entropy(rho) == pytest.approx(0.0, abs=1e-10)


def test_maximally_mixed_extremes():
    rho = maximally_mixed(4)
    assert purity(rho) == pytest.approx(0.25)
    assert von_neumann_entropy(rho) == pytest.approx(np.log(4))
    assert von_neumann_entropy(rho, base=2) == pytest.approx(2.0)


def test_different_ensembles_give_one_density_matrix():
    z_basis = mixture([0.5, 0.5], [UP, DOWN])
    x_basis = mixture([0.5, 0.5], [PLUS, np.array([1, -1]) / np.sqrt(2)])
    np.testing.assert_allclose(z_basis, x_basis, atol=1e-15)


def test_validity_checks_detect_each_defect():
    assert not is_density_matrix(np.array([[0.5, 0.3], [0.0, 0.5]]))  # not Hermitian
    assert not is_density_matrix(np.eye(2))  # trace 2
    assert not is_density_matrix(np.diag([1.2, -0.2]))  # negative eigenvalue
    assert validity_defects(np.diag([1.2, -0.2]))[2] == pytest.approx(0.2)


def test_bloch_round_trip_and_purity(rng):
    for _ in range(20):
        rho = random_rho(rng)
        r = bloch_vector_from_rho(rho)
        np.testing.assert_allclose(rho_from_bloch(r), rho, atol=1e-12)
        assert purity(rho) == pytest.approx(0.5 * (1 + r @ r))


def test_fidelity_and_trace_distance(rng):
    rho, sigma = random_rho(rng), random_rho(rng)
    assert fidelity(rho, rho) == pytest.approx(1.0)
    assert fidelity(rho, sigma) == pytest.approx(fidelity(sigma, rho))
    psi = random_ket(rng, 2)
    expected = np.real(np.vdot(psi, sigma @ psi))
    assert fidelity(density_matrix(psi), sigma) == pytest.approx(expected)
    assert trace_distance(density_matrix(UP), density_matrix(DOWN)) == pytest.approx(1.0)
    # for qubits the trace distance is half the Bloch-vector separation
    sep = np.linalg.norm(bloch_vector_from_rho(rho) - bloch_vector_from_rho(sigma))
    assert trace_distance(rho, sigma) == pytest.approx(0.5 * sep)


# --- composite systems ------------------------------------------------------


def test_partial_trace_of_products(rng):
    a, b, c = random_rho(rng, 2), random_rho(rng, 3), random_rho(rng, 2)
    rho = tensor(a, b, c)
    for keep, expected in (([0], a), ([1], b), ([2], c), ([0, 2], tensor(a, c))):
        np.testing.assert_allclose(partial_trace(rho, [2, 3, 2], keep), expected, atol=1e-12)


def test_partial_trace_defines_local_expectations(rng):
    rho = random_rho(rng, 6)
    a = np.diag([1.0, -2.0])
    reduced = partial_trace(rho, [2, 3], [0])
    assert is_density_matrix(reduced)
    assert np.trace(reduced @ a) == pytest.approx(np.trace(rho @ tensor(a, np.eye(3))))


def test_schmidt_symmetry_of_entanglement_entropy(rng):
    psi = random_ket(rng, 8)
    sa = entanglement_entropy(psi, [2, 4], [0])
    sb = entanglement_entropy(psi, [2, 4], [1])
    assert sa == pytest.approx(sb)
    assert 0 <= sa <= np.log(2) + 1e-12


@pytest.mark.parametrize("index", range(4))
def test_bell_states_are_maximally_entangled(index):
    psi = bell_state(index)
    rho = density_matrix(psi)
    assert concurrence(rho) == pytest.approx(1.0)
    np.testing.assert_allclose(partial_trace(rho, [2, 2], [0]), maximally_mixed(2), atol=1e-15)
    assert entanglement_entropy(psi, [2, 2], [0]) == pytest.approx(np.log(2))


def test_concurrence_of_pure_and_product_states(rng):
    assert concurrence(tensor(random_rho(rng), random_rho(rng))) == pytest.approx(0, abs=1e-7)
    psi = random_ket(rng, 4)
    expected = 2 * abs(psi[0] * psi[3] - psi[1] * psi[2])
    assert concurrence(density_matrix(psi)) == pytest.approx(expected, abs=1e-7)


# --- channels ---------------------------------------------------------------

CHANNELS = [dephasing(0.25), bit_flip(0.25), depolarizing(0.4), amplitude_damping(0.6)]


@pytest.mark.parametrize("channel", CHANNELS, ids=lambda c: c.name)
def test_channels_are_cptp(channel, rng):
    assert channel.is_trace_preserving()
    assert np.linalg.eigvalsh(channel.choi()).min() >= -1e-12
    assert np.trace(channel.choi()) == pytest.approx(2.0)
    for _ in range(20):
        assert is_density_matrix(channel.apply(random_rho(rng)))


@pytest.mark.parametrize("channel", CHANNELS, ids=lambda c: c.name)
def test_bloch_map_reproduces_the_channel(channel, rng):
    m, c = bloch_map(channel)
    rho = random_rho(rng)
    np.testing.assert_allclose(
        bloch_vector_from_rho(channel.apply(rho)),
        m @ bloch_vector_from_rho(rho) + c,
        atol=1e-12,
    )


def test_bloch_maps_have_the_expected_form():
    expected = {
        "dephasing": (np.diag([0.5, 0.5, 1.0]), [0, 0, 0]),
        "bit flip": (np.diag([1.0, 0.5, 0.5]), [0, 0, 0]),
        "depolarizing": (0.6 * np.eye(3), [0, 0, 0]),
        "amplitude damping": (np.diag([np.sqrt(0.4), np.sqrt(0.4), 0.4]), [0, 0, -0.6]),
    }
    for channel in CHANNELS:
        m, c = bloch_map(channel)
        np.testing.assert_allclose(m, expected[channel.name][0], atol=1e-12)
        np.testing.assert_allclose(c, expected[channel.name][1], atol=1e-12)


def test_composition_adds_decay_times(rng):
    g1, g2 = 0.3, 0.5
    rho = random_rho(rng)
    composed = amplitude_damping(g2).compose(amplitude_damping(g1))
    direct = amplitude_damping(1 - (1 - g1) * (1 - g2))
    np.testing.assert_allclose(composed.apply(rho), direct.apply(rho), atol=1e-12)
    np.testing.assert_allclose(identity_channel().apply(rho), rho)


def test_local_channel_leaves_the_other_subsystem_alone(rng):
    rho = random_rho(rng, 4)
    out = amplitude_damping(0.7).acting_on(1, [2, 2]).apply(rho)
    np.testing.assert_allclose(
        partial_trace(out, [2, 2], [0]), partial_trace(rho, [2, 2], [0]), atol=1e-12
    )


def test_transpose_is_positive_but_not_completely_positive():
    # partial transpose of a Bell state has eigenvalue -1/2
    rho = density_matrix(bell_state(0)).reshape(2, 2, 2, 2)
    transposed = rho.transpose(0, 3, 2, 1).reshape(4, 4)
    assert np.linalg.eigvalsh(transposed).min() == pytest.approx(-0.5)


# --- Lindblad equation ------------------------------------------------------


def test_vectorisation_identity(rng):
    a, rho, b = (rng.normal(size=(3, 3)) for _ in range(3))
    np.testing.assert_allclose(vectorise(a @ rho @ b), np.kron(b.T, a) @ vectorise(rho))
    np.testing.assert_allclose(unvectorise(vectorise(rho), 3), rho)


def test_closed_system_limit_is_unitary(rng):
    h = 0.5 * (1.3 * SX + 0.4 * SZ)
    rho = random_rho(rng)
    out = evolve_density(rho, lindbladian(h), 2.7)
    w, v = np.linalg.eigh(h)
    u = (v * np.exp(-2.7j * w)) @ v.conj().T
    np.testing.assert_allclose(out, u @ rho @ u.conj().T, atol=1e-12)
    assert purity(out) == pytest.approx(purity(rho))


def test_lindblad_keeps_states_physical(rng):
    h = random_rho(rng, 3)
    jumps = [(0.8, random_rho(rng, 3)), (0.2, rng.normal(size=(3, 3)))]
    states = evolve_density_series(
        density_matrix(random_ket(rng, 3)), lindbladian(h, jumps), np.linspace(0, 5, 21)
    )
    for rho in states:
        assert is_density_matrix(rho, atol=1e-10)


def test_series_matches_single_exponentials_on_uneven_grid(rng):
    superop = lindbladian(0.5 * SZ, [(0.3, SIGMA_MINUS)])
    rho = random_rho(rng)
    times = np.array([0.0, 0.1, 0.5, 1.7, 1.8])
    for t, state in zip(times, evolve_density_series(rho, superop, times), strict=True):
        np.testing.assert_allclose(state, evolve_density(rho, superop, t), atol=1e-12)


def test_matches_a_general_ode_solver():
    superop = lindbladian(SZ + 0.3 * SX, relaxation_jumps(6.0, 4.0, -0.6))
    rho0 = density_matrix(PLUS)
    sol = solve_ivp(lambda _, y: superop @ y, (0, 8.0), vectorise(rho0), rtol=1e-11, atol=1e-13)
    np.testing.assert_allclose(
        sol.y[:, -1], vectorise(evolve_density(rho0, superop, 8.0)), atol=1e-8
    )


@pytest.mark.parametrize("equilibrium", [-1.0, -0.6, 0.0, 0.5])
def test_lindblad_agrees_with_bloch_equations(equilibrium):
    omega, t1, t2 = np.array([0.7, -0.2, 2.0]), 6.0, 4.0
    superop = lindbladian(
        0.5 * sum(w * s for w, s in zip(omega, PAULI, strict=True)),
        relaxation_jumps(t1, t2, equilibrium),
    )
    s0 = np.array([0.6, 0.0, 0.8])
    for t in (0.0, 0.4, 3.0, 15.0):
        rho = evolve_density(rho_from_bloch(s0), superop, t)
        np.testing.assert_allclose(
            bloch_vector_from_rho(rho),
            bloch_solution(s0, omega, t1, t2, t, equilibrium),
            atol=1e-11,
        )


def test_t1_and_t2_decay_laws():
    t1, t2 = 5.0, 3.0
    superop = lindbladian(np.zeros((2, 2)), relaxation_jumps(t1, t2))
    t = 2.2
    s = bloch_vector_from_rho(evolve_density(rho_from_bloch([0.6, 0, 0.8]), superop, t))
    assert s[0] == pytest.approx(0.6 * np.exp(-t / t2))
    assert s[2] == pytest.approx(-1 + 1.8 * np.exp(-t / t1))
    m, b = bloch_equations([0, 0, 0], t1, t2)
    np.testing.assert_allclose(np.linalg.solve(m, -b), [0, 0, -1], atol=1e-15)


@pytest.mark.parametrize("kt", [0.2, 1.0, 5.0])
def test_thermal_steady_state_obeys_boltzmann(kt):
    s_eq = -np.tanh(0.5 / kt)  # in units of the level spacing
    superop = lindbladian(0.5 * SZ, relaxation_jumps(2.0, 1.5, s_eq))
    rho = steady_state(superop)
    assert is_density_matrix(rho)
    assert np.real(rho[0, 0] / rho[1, 1]) == pytest.approx(np.exp(-1 / kt), rel=1e-10)


def test_steady_state_rejects_a_degenerate_generator():
    with pytest.raises(ValueError, match="not unique"):
        steady_state(lindbladian(SZ, [(1.0, SZ)]))


@pytest.mark.parametrize("big_t", [2.0, 20.0])
def test_damped_rabi_closed_form(big_t):
    omega1 = 1.0
    superop = lindbladian(0.5 * omega1 * SX, relaxation_jumps(big_t, big_t, 0.0))
    for t in (0.5, 3.0, 11.0):
        rho = evolve_density(density_matrix(UP), superop, t)
        sz = np.real(np.trace(rho @ SZ))
        assert sz == pytest.approx(np.exp(-t / big_t) * np.cos(omega1 * t), abs=1e-12)


# --- decay of entanglement --------------------------------------------------


def local_noise(rho, channel):
    for k in (0, 1):
        rho = channel.acting_on(k, [2, 2]).apply(rho)
    return rho


@pytest.mark.parametrize("g", [0.0, 0.2, 0.45, 0.7, 1.0])
def test_entanglement_closed_forms(g):
    phi, psi = density_matrix(bell_state(0)), density_matrix(bell_state(2))
    p = g / 2  # coherence of each qubit then shrinks by 1 - g
    assert concurrence(local_noise(phi, dephasing(p))) == pytest.approx((1 - g) ** 2, abs=1e-7)
    assert concurrence(local_noise(psi, amplitude_damping(g))) == pytest.approx(1 - g, abs=1e-7)
    assert concurrence(local_noise(phi, amplitude_damping(g))) == pytest.approx(
        (1 - g) ** 2, abs=1e-7
    )


def test_entanglement_sudden_death():
    alpha, beta = np.sqrt(0.2), np.sqrt(0.8)
    rho = density_matrix(np.array([beta, 0, 0, alpha]))
    for g in (0.1, 0.4, 0.49, 0.51, 0.8):
        expected = max(0.0, 2 * (1 - g) * (alpha * beta - g * beta**2))
        assert concurrence(local_noise(rho, amplitude_damping(g))) == pytest.approx(
            expected, abs=1e-7
        )
    after = local_noise(rho, amplitude_damping(0.51))
    assert concurrence(after) == 0.0
    # each qubit is still coherent with the ground state: the pair has not fully decayed
    assert np.real(after[0, 0]) > 0.1


# --- spin environment -------------------------------------------------------


@pytest.mark.parametrize("n", [1, 3, 8])
def test_partial_trace_gives_the_product_formula(n, rng):
    g = rng.uniform(0.2, 1.0, n)
    system = np.array([0.6, 0.8j])
    rho0 = density_matrix(system)
    for t in (0.0, 0.7, 4.0):
        assert np.linalg.norm(joint_state(system, g, t)) == pytest.approx(1.0)
        rho = reduced_system_state(system, g, t)
        assert is_density_matrix(rho)
        np.testing.assert_allclose(np.diag(rho), np.diag(rho0), atol=1e-12)
        assert rho[0, 1] == pytest.approx(rho0[0, 1] * decoherence_factor(g, t), abs=1e-12)


def test_single_environment_spin_revives_completely():
    g = np.array([0.3])
    assert decoherence_factor(g, np.pi / (2 * g[0])) == pytest.approx(0.0, abs=1e-15)
    rho = reduced_system_state(PLUS, g, np.pi / g[0])
    assert purity(rho) == pytest.approx(1.0)


# --- input validation -------------------------------------------------------


@pytest.mark.parametrize(
    "call",
    [
        lambda: density_matrix(np.zeros(2)),
        lambda: mixture([0.7, 0.7], [UP, DOWN]),
        lambda: mixture([1.0], [UP, DOWN]),
        lambda: maximally_mixed(0),
        lambda: rho_from_bloch([1, 1, 0]),
        lambda: bloch_vector_from_rho(np.eye(3)),
        lambda: partial_trace(np.eye(4), [2, 3], [0]),
        lambda: partial_trace(np.eye(4), [2, 2], [2]),
        lambda: bell_state(4),
        lambda: concurrence(np.eye(2)),
        lambda: dephasing(1.5),
        lambda: amplitude_damping(-0.1),
        lambda: Channel((np.eye(2), np.eye(3))),
        lambda: dephasing(0.1).acting_on(0, [3, 2]),
        lambda: bloch_map(identity_channel(3)),
        lambda: lindbladian(np.eye(2), [(-1.0, SZ)]),
        lambda: relaxation_jumps(1.0, 3.0),
        lambda: relaxation_jumps(-1.0, 1.0),
        lambda: relaxation_jumps(1.0, 1.0, 2.0),
        lambda: evolve_density_series(maximally_mixed(2), np.zeros((4, 4)), np.array([1.0, 0.5])),
    ],
)
def test_invalid_input_raises(call):
    with pytest.raises(ValueError):
        call()
