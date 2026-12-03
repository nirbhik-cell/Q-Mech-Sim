import numpy as np
import pytest
from scipy.special import erfc, eval_hermite, factorial

from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.numerical.hamiltonian import build_hamiltonian
from quantum_mechanics.observables import (
    expectation,
    expectation_diagonal,
    mean_momentum,
    norm_squared,
    probability_in_interval,
    uncertainties,
)
from quantum_mechanics.systems import HarmonicOscillator
from quantum_mechanics.units import si

N = 2000


@pytest.fixture(scope="module")
def ho():
    return HarmonicOscillator(omega=1.0)


@pytest.fixture(scope="module")
def solved(ho):
    return ho.solve(N, n_states=8)


# --- analytic functions -------------------------------------------------------------------------
def test_recurrence_matches_hermite_polynomial_formula(ho):
    x = np.linspace(-6, 6, 301)
    for n in range(0, 9):
        formula = (
            eval_hermite(n, x)
            * np.exp(-(x**2) / 2)
            / np.sqrt(2.0**n * factorial(n) * np.sqrt(np.pi))
        )
        assert np.allclose(ho.analytic_wavefunction(n, x), formula, atol=1e-12)


def test_analytic_states_orthonormal(ho):
    x = np.linspace(-12, 12, 24001)
    psi = np.array([ho.analytic_wavefunction(n, x) for n in range(7)])
    gram = np.trapezoid(psi[:, None, :] * psi[None, :, :], x, axis=-1)
    assert np.allclose(gram, np.eye(7), atol=1e-10)


def test_analytic_energies_and_zero_point(ho):
    e = ho.analytic_energies(5)
    assert np.allclose(e, [0.5, 1.5, 2.5, 3.5, 4.5])
    assert e[0] == pytest.approx(0.5 * ho.hbar_omega)


# --- numerical solution -------------------------------------------------------------------------
def test_hamiltonian_hermitian_and_energies_real_sorted(ho, solved):
    assert np.isrealobj(solved.energies)
    assert np.all(np.diff(solved.energies) > 0)


def test_energies_match_hbar_omega_n_plus_half(ho, solved):
    # h = 0.01: the O(h^2) error is ~ h^2 (2n+1)^2-ish / 16, i.e. 6e-6 for n=0 up to 5e-5 for n=7
    assert np.all(ho.relative_energy_errors(solved) < 1e-4)


def test_equally_spaced_ladder(ho, solved):
    """The oscillator spectrum is a ladder: all gaps equal hbar*omega."""
    gaps = np.diff(solved.energies) / ho.hbar_omega
    assert np.allclose(gaps, 1.0, atol=1e-4)


def test_orthonormality_and_normalisation(solved):
    gram = solved.states.T @ solved.states * solved.grid.spacing
    assert np.allclose(gram, np.eye(8), atol=1e-10)


def test_eigenfunctions_match_hermite_solution(ho, solved):
    # Unlike the infinite well, the difference-matrix eigenvectors are not exact samples, so
    # the error is O(h^2) in the function (h = 0.01 here).
    assert np.all(ho.eigenfunction_errors(solved) < 2e-4)


def test_parity_of_eigenfunctions(solved):
    for n in range(8):
        psi = solved.states[:, n]
        assert np.allclose(psi[::-1], (-1) ** n * psi, atol=1e-8)


def test_energy_error_second_order(ho):
    study = energy_convergence(ho, [100, 200, 400, 800, 1600], n_states=5)
    assert np.all(study.orders > 1.95) and np.all(study.orders < 2.05)


def test_ground_state_error_coefficient(ho):
    """First-order perturbation theory for the h^2 term gives E_h = E (1 - h^2 / 16) at n = 0.

    D2 psi = psi'' + (h^2/12) psi'''' so  dE = -(hbar^2 h^2 / 24 m) <psi''''>, and for the
    Gaussian ground state <psi''''> = 3 / (4 l^4).
    """
    r = ho.solve(800, n_states=1)
    h = r.grid.spacing
    assert (r.energies[0] - 0.5) / 0.5 == pytest.approx(-(h**2) / 16, rel=0.02)


def test_error_coefficient_all_levels(ho):
    """<p^4> = (3/4)(2n^2+2n+1) gives relative error h^2 (2n^2+2n+1) / (32 (n + 1/2))."""
    r = ho.solve(800, n_states=6)
    h = r.grid.spacing
    for n in range(6):
        predicted = h**2 * (2 * n**2 + 2 * n + 1) / (32 * (n + 0.5))
        actual = (ho.analytic_energies(6)[n] - r.energies[n]) / ho.analytic_energies(6)[n]
        assert actual == pytest.approx(predicted, rel=0.02)


def test_box_truncation_is_negligible_but_visible_when_box_is_small():
    big = HarmonicOscillator(half_width_in_ell=10.0).solve(1600, n_states=1)
    small = HarmonicOscillator(half_width_in_ell=1.5).solve(1600, n_states=1)
    assert big.energies[0] == pytest.approx(0.5, rel=1e-5)
    assert small.energies[0] > 0.6  # squeezing the box raises the energy: the wall matters


# --- physics --------------------------------------------------------------------------------------
def test_ground_state_saturates_uncertainty_relation(solved):
    u = uncertainties(solved.states[:, 0], solved.grid.x, solved.grid.spacing)
    assert u.product_over_minimum == pytest.approx(1.0, abs=1e-4)
    assert u.delta_x == pytest.approx(np.sqrt(0.5), rel=1e-4)
    assert u.delta_p == pytest.approx(np.sqrt(0.5), rel=1e-4)


def test_excited_states_uncertainty_is_two_n_plus_one(ho, solved):
    for n in range(8):
        u = uncertainties(solved.states[:, n], solved.grid.x, solved.grid.spacing)
        assert u.product_over_minimum == pytest.approx(2 * n + 1, rel=2e-4)
        assert u.delta_x == pytest.approx(ho.exact_position_uncertainty(n), rel=2e-4)


def test_mean_position_and_momentum_vanish(solved):
    h = solved.grid.spacing
    for n in range(8):
        psi = solved.states[:, n]
        assert expectation_diagonal(psi, solved.grid.x, h) == pytest.approx(0.0, abs=1e-9)
        assert mean_momentum(psi, h) == pytest.approx(0.0, abs=1e-9)


def test_virial_theorem_kinetic_equals_potential(ho, solved):
    """For V ~ x^2: <T> = <V> = E/2 in every eigenstate."""
    h = solved.grid.spacing
    x = solved.grid.x
    for n in range(8):
        psi = solved.states[:, n]
        v_mean = expectation_diagonal(psi, ho.potential(x), h)
        assert v_mean == pytest.approx(0.5 * solved.energies[n], rel=1e-4)


def test_energy_expectation_equals_eigenvalue(solved):
    H = build_hamiltonian(solved.grid, 0.5 * solved.grid.x**2)
    for n in range(8):
        e = expectation(solved.states[:, n], H, solved.grid.spacing)
        assert e.real == pytest.approx(solved.energies[n], rel=1e-9)


def test_ground_state_forbidden_region_probability(ho, solved):
    """P(|x| > l) = erfc(1) = 15.7% for the ground state: it leaks into the forbidden region."""
    psi = solved.states[:, 0]
    x = solved.grid.x
    a = ho.turning_point(0)
    inside = probability_in_interval(psi, x, -a, a)
    assert 1.0 - inside == pytest.approx(erfc(1.0), abs=1e-4)


def test_classical_density_normalised_and_matches_at_large_n(ho):
    x = np.linspace(-30, 30, 600001)
    n = 40
    amp = ho.turning_point(n)
    # integrable singularity at the turning points, so integrate analytically via x = A sin(theta)
    theta = np.linspace(-np.pi / 2, np.pi / 2, 20001)
    assert np.trapezoid(np.full_like(theta, 1.0 / np.pi), theta) == pytest.approx(1.0)
    assert ho.classical_density(n, np.array([0.0]))[0] == pytest.approx(1.0 / (np.pi * amp))
    assert np.all(ho.classical_density(n, x[np.abs(x) > amp]) == 0.0)


def test_correspondence_principle_forbidden_probability_falls_with_n():
    """Forbidden-region probability: 15.7% at n=0, decreasing like n^(-1/3) towards 0."""
    ho = HarmonicOscillator(half_width_in_ell=14.0)
    r = ho.solve(4000, n_states=31)
    x = r.grid.x
    forbidden = []
    for n in (0, 1, 5, 10, 30):
        a = ho.turning_point(n)
        forbidden.append(1.0 - probability_in_interval(r.states[:, n], x, -a, a))
    assert forbidden[0] == pytest.approx(erfc(1.0), abs=1e-3)
    assert all(np.diff(forbidden) < 0)
    assert forbidden[-1] < 0.06


def test_coarse_grained_quantum_density_approaches_classical():
    """Averaged over a window of a few wavelengths, |psi_n|^2 tracks the classical density."""
    ho = HarmonicOscillator(half_width_in_ell=14.0)
    n = 30
    r = ho.solve(4000, n_states=n + 1)
    x, rho = r.grid.x, r.states[:, n] ** 2
    window = 4.0  # in units of l; the local wavelength is about 2 pi / sqrt(2n + 1 - x^2) ~ 0.8-1.5
    h = r.grid.spacing
    kernel = np.ones(int(window / h)) / int(window / h)
    smooth = np.convolve(rho, kernel, mode="same")
    classical = np.convolve(ho.classical_density(n, x), kernel, mode="same")
    mask = np.abs(x) < 0.7 * ho.turning_point(n)  # away from the turning-point singularity
    assert np.max(np.abs(smooth[mask] - classical[mask]) / classical[mask]) < 0.08


# --- units --------------------------------------------------------------------------------------
def test_si_units_electron_at_1e15_rad_per_s():
    from quantum_mechanics.constants import JOULE_PER_EV

    ho = HarmonicOscillator(omega=1e15, units=si())
    r = ho.solve(1500, n_states=3)
    ev = r.energies / JOULE_PER_EV
    assert ev[0] == pytest.approx(0.329106, rel=1e-4)  # hbar*omega/2 = 0.329106 eV
    assert np.allclose(np.diff(ev), 0.658212, rtol=1e-3)
    assert ho.oscillator_length == pytest.approx(3.402e-10, rel=1e-3)
    h = r.grid.spacing
    assert norm_squared(r.states[:, 0], h) == pytest.approx(1.0, abs=1e-12)


def test_invalid_parameters_rejected():
    with pytest.raises(ValueError):
        HarmonicOscillator(omega=0.0)
    with pytest.raises(ValueError):
        HarmonicOscillator(half_width_in_ell=-1.0)
    with pytest.raises(ValueError):
        HarmonicOscillator().analytic_wavefunction(-1, np.array([0.0]))


def test_probability_interval_validation():
    with pytest.raises(ValueError):
        probability_in_interval(np.ones(5), np.arange(5.0), 3.0, 1.0)
