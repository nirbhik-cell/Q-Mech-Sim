"""Tests for the time-evolution package: propagators, diagnostics and exact references."""

from __future__ import annotations

import numpy as np
import pytest

from quantum_mechanics.dynamics import (
    CrankNicolson,
    RungeKutta4,
    SpectralPropagator,
    SplitOperator,
    classical_driven_oscillator,
    coherent_state,
    evolve,
    fidelity,
    free_gaussian,
    free_gaussian_width,
    gaussian_wavepacket,
    l2_distance,
    well_revival_time,
)
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.units import DIMENSIONLESS, si


def _normalised(psi: np.ndarray, h: float) -> np.ndarray:
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * h)


@pytest.fixture(scope="module")
def oscillator():
    """Coarse oscillator grid (h = 0.2) with a displaced coherent state."""
    grid = Grid1D(-10.0, 10.0, 99)
    v = 0.5 * grid.x**2
    psi0 = _normalised(coherent_state(grid.x, 2.0, 0.0, 1.0), grid.spacing)
    return grid, v, psi0


# ------------------------------------------------------------------ states and references
def test_gaussian_packet_moments():
    grid = Grid1D(-20.0, 20.0, 1999)
    psi = gaussian_wavepacket(grid.x, 1.5, 0.8, 3.0, spacing=grid.spacing)
    h = grid.spacing
    dens = np.abs(psi) ** 2 * h
    assert dens.sum() == pytest.approx(1.0, abs=1e-14)
    assert np.sum(dens * grid.x) == pytest.approx(1.5, abs=1e-10)
    var = np.sum(dens * grid.x**2) - 1.5**2
    assert np.sqrt(var) == pytest.approx(0.8, abs=1e-10)
    # <p> = hbar k0 from the finite-difference derivative
    dpsi = np.gradient(psi, h)
    p_mean = np.real(np.sum(np.conj(psi) * -1j * dpsi) * h)
    assert p_mean == pytest.approx(3.0, abs=3e-3)  # central-difference error ~ (k h)^2 / 6


def test_gaussian_requires_positive_width():
    with pytest.raises(ValueError):
        gaussian_wavepacket(np.zeros(3), 0.0, 0.0)


def test_free_gaussian_reduces_to_initial_state_and_stays_normalised():
    x = np.linspace(-60, 60, 24001)
    start = gaussian_wavepacket(x, -2.0, 1.2, 1.5)
    assert np.allclose(free_gaussian(x, 0.0, -2.0, 1.2, 1.5), start, atol=1e-14)
    for t in (3.0, 10.0):
        dens = np.abs(free_gaussian(x, t, -2.0, 1.2, 1.5)) ** 2
        assert np.trapezoid(dens, x) == pytest.approx(1.0, abs=1e-9)


def test_free_gaussian_width_matches_the_exact_packet():
    x = np.linspace(-80, 80, 32001)
    for t in (0.0, 2.0, 7.0):
        dens = np.abs(free_gaussian(x, t, 0.0, 1.0, 0.0)) ** 2
        width = np.sqrt(np.trapezoid(dens * x**2, x))
        assert width == pytest.approx(float(free_gaussian_width(1.0, t)), rel=1e-8)


def test_free_gaussian_satisfies_the_schrodinger_equation():
    x = np.linspace(-15, 15, 6001)
    t, dt = 1.3, 1e-5
    psi = free_gaussian(x, t, 0.0, 1.0, 2.0)
    dpsi_dt = (
        free_gaussian(x, t + dt, 0.0, 1.0, 2.0) - free_gaussian(x, t - dt, 0.0, 1.0, 2.0)
    ) / (2 * dt)
    d2 = np.gradient(np.gradient(psi, x), x)
    residual = 1j * dpsi_dt + 0.5 * d2
    assert np.max(np.abs(residual[200:-200])) < 2e-4


def test_free_gaussian_uses_the_unit_system():
    units = si()
    sigma = 1e-10
    x = np.linspace(-5e-9, 5e-9, 20001)
    t = 1e-15
    dens = np.abs(free_gaussian(x, t, 0.0, sigma, 0.0, units)) ** 2
    width = np.sqrt(np.trapezoid(dens * x**2, x))
    assert width == pytest.approx(float(free_gaussian_width(sigma, t, units)), rel=1e-7)
    assert width > sigma * 1.01


def test_classical_orbit_without_force_is_harmonic():
    t = np.linspace(0, 10, 101)
    x, p = classical_driven_oscillator(t, 1.0, lambda _t: 0.0, x0=2.0, p0=0.5)
    assert np.allclose(x, 2.0 * np.cos(t) + 0.5 * np.sin(t), atol=1e-9)
    assert np.allclose(p, -2.0 * np.sin(t) + 0.5 * np.cos(t), atol=1e-9)


def test_classical_resonance_grows_linearly():
    t = np.linspace(0, 12, 121)
    x, _ = classical_driven_oscillator(t, 1.0, lambda s: 0.5 * np.cos(s))
    assert np.allclose(x, 0.25 * t * np.sin(t), atol=1e-8)


def test_revival_time_formula():
    assert well_revival_time(1.0) == pytest.approx(4.0 / np.pi)
    assert well_revival_time(2.0) == pytest.approx(16.0 / np.pi)


# ------------------------------------------------------------------------- propagators
def test_spectral_uses_the_eigenvalues_of_the_hamiltonian(oscillator):
    grid, v, _ = oscillator
    prop = SpectralPropagator(grid, v)
    dense = np.linalg.eigvalsh(prop.hamiltonian().toarray())
    assert np.allclose(prop.energies, dense, atol=1e-12)
    assert np.allclose(prop.modes.T @ prop.modes, np.eye(grid.n_points), atol=1e-12)


def test_spectral_keeps_a_stationary_state_stationary(oscillator):
    grid, v, _ = oscillator
    prop = SpectralPropagator(grid, v)
    ground = prop.modes[:, 0] / np.sqrt(grid.spacing)
    out = prop.step(ground.astype(complex), 0.0, 3.7)
    assert np.allclose(out, np.exp(-1j * prop.energies[0] * 3.7) * ground, atol=1e-12)


def test_spectral_truncation_keeps_the_lowest_modes(oscillator):
    grid, v, psi0 = oscillator
    full = SpectralPropagator(grid, v)
    trunc = SpectralPropagator(grid, v, n_modes=40)
    assert trunc.n_modes == 40
    assert np.allclose(trunc.energies, full.energies[:40])
    # the coherent state sits in the lowest ~25 levels, so truncation changes almost nothing
    assert l2_distance(full.step(psi0, 0, 2.0), trunc.step(psi0, 0, 2.0), grid.spacing) < 1e-6


def test_spectral_rejects_time_dependent_potentials(oscillator):
    grid, v, _ = oscillator
    with pytest.raises(ValueError, match="time-independent"):
        SpectralPropagator(grid, lambda _t: v)


def test_spectral_rejects_bad_mode_count(oscillator):
    grid, v, _ = oscillator
    with pytest.raises(ValueError):
        SpectralPropagator(grid, v, n_modes=0)


def test_split_operator_with_no_potential_equals_spectral_evolution():
    grid = Grid1D(-20.0, 20.0, 799)
    zero = np.zeros(grid.n_points)
    psi = gaussian_wavepacket(grid.x, -3.0, 1.0, 2.0, spacing=grid.spacing)
    a = SplitOperator(grid, zero).step(psi, 0.0, 2.5)
    b = SpectralPropagator(grid, zero).step(psi, 0.0, 2.5)
    assert np.allclose(a, b, atol=1e-11)


def test_split_operator_kinetic_option_changes_the_dispersion():
    grid = Grid1D(-20.0, 20.0, 399)
    fd = SplitOperator(grid, np.zeros(399), kinetic="fd")
    sp = SplitOperator(grid, np.zeros(399), kinetic="spectral")
    assert np.allclose(fd.kinetic_eigenvalues[:3], sp.kinetic_eigenvalues[:3], rtol=1e-3)
    assert not np.allclose(fd.kinetic_eigenvalues[-10:], sp.kinetic_eigenvalues[-10:], rtol=0.1)
    with pytest.raises(ValueError):
        SplitOperator(grid, np.zeros(399), kinetic="bogus")


def test_sine_transform_diagonalises_the_finite_difference_kinetic_energy():
    grid = Grid1D(-5.0, 5.0, 150)
    prop = SplitOperator(grid, np.zeros(150))
    rng = np.random.default_rng(1)
    psi = rng.normal(size=150) + 1j * rng.normal(size=150)
    t_psi = prop.kinetic @ psi
    import scipy.fft as sfft

    via_dst = sfft.dst(
        prop.kinetic_eigenvalues * sfft.dst(psi, type=1, norm="ortho"), type=1, norm="ortho"
    )
    assert np.allclose(t_psi, via_dst, atol=1e-10)


def test_propagators_agree_for_one_small_step(oscillator):
    grid, v, psi0 = oscillator
    ref = SpectralPropagator(grid, v).step(psi0, 0.0, 1e-3)
    for cls in (CrankNicolson, SplitOperator, RungeKutta4):
        out = cls(grid, v).step(psi0, 0.0, 1e-3)
        assert l2_distance(out, ref, grid.spacing) < 1e-8


def test_time_dependent_callable_equal_to_a_constant_matches_the_static_case(oscillator):
    grid, v, psi0 = oscillator
    for cls in (CrankNicolson, SplitOperator, RungeKutta4):
        static = cls(grid, v).step(psi0, 0.0, 0.01)
        dynamic = cls(grid, lambda _t, v=v: v).step(psi0, 0.0, 0.01)
        assert np.allclose(static, dynamic, atol=1e-14)


def test_potential_shape_is_validated():
    grid = Grid1D(0.0, 1.0, 20)
    with pytest.raises(ValueError, match="shape"):
        CrankNicolson(grid, np.zeros(19))
    prop = CrankNicolson(grid, lambda _t: np.zeros(19))
    with pytest.raises(ValueError, match="shape"):
        prop.step(np.ones(20, dtype=complex), 0.0, 0.1)


def test_energy_of_a_stationary_state_equals_its_eigenvalue(oscillator):
    grid, v, _ = oscillator
    prop = SpectralPropagator(grid, v)
    ground = (prop.modes[:, 1] / np.sqrt(grid.spacing)).astype(complex)
    assert prop.energy(ground) == pytest.approx(prop.energies[1], abs=1e-10)


# --------------------------------------------------------------------- evolve() contract
def test_evolve_requires_integer_number_of_steps(oscillator):
    grid, v, psi0 = oscillator
    prop = CrankNicolson(grid, v)
    with pytest.raises(ValueError, match="multiple"):
        evolve(prop, psi0, 1.0, 0.3)
    with pytest.raises(ValueError):
        evolve(prop, psi0, 1.0, -0.1)
    with pytest.raises(ValueError):
        evolve(prop, psi0[:-1], 1.0, 0.1)
    with pytest.raises(ValueError):
        evolve(prop, psi0, 1.0, 0.1, record_every=0)


def test_evolve_records_times_states_and_final_state(oscillator):
    grid, v, psi0 = oscillator
    traj = evolve(CrankNicolson(grid, v), psi0, 1.0, 0.1, record_every=5, store_states=True)
    assert np.allclose(traj.times, [0.0, 0.5, 1.0])
    assert traj.states.shape == (3, grid.n_points)
    assert np.array_equal(traj.states[-1], traj.final)
    assert traj.norms[0] == pytest.approx(1.0, abs=1e-14)
    assert traj.mean_x[0] == pytest.approx(2.0, abs=1e-6)
    assert traj.std_x[0] == pytest.approx(np.sqrt(0.5), abs=2e-3)


def test_evolve_without_state_storage_returns_none(oscillator):
    grid, v, psi0 = oscillator
    assert evolve(CrankNicolson(grid, v), psi0, 0.5, 0.1).states is None


# --------------------------------------------------------------------- temporal accuracy
@pytest.fixture(scope="module")
def temporal_errors(oscillator):
    grid, v, psi0 = oscillator
    period = 2 * np.pi
    reference = SpectralPropagator(grid, v).step(psi0, 0.0, period)
    steps = [512, 1024, 2048]
    out = {}
    for name, cls in (("cn", CrankNicolson), ("split", SplitOperator), ("rk4", RungeKutta4)):
        errs = [
            l2_distance(
                evolve(cls(grid, v), psi0, period, period / n).final, reference, grid.spacing
            )
            for n in steps
        ]
        out[name] = np.array(errs)
    return out


@pytest.mark.parametrize(("name", "order"), [("cn", 2.0), ("split", 2.0), ("rk4", 4.0)])
def test_temporal_order_of_each_scheme(temporal_errors, name, order):
    ratios = temporal_errors[name][:-1] / temporal_errors[name][1:]
    assert np.all(np.abs(np.log2(ratios) - order) < 0.05), ratios


def test_strang_is_more_accurate_than_crank_nicolson_at_equal_step(temporal_errors):
    assert np.all(temporal_errors["split"] < temporal_errors["cn"] / 10)


# ---------------------------------------------------------------------- conservation laws
@pytest.fixture(scope="module")
def conservation():
    grid = Grid1D(-10.0, 10.0, 199)
    v = 0.5 * grid.x**2
    psi0 = _normalised(coherent_state(grid.x, 2.0, 0.0, 1.0), grid.spacing)
    period = 2 * np.pi
    dt = period / 600.0
    runs = {}
    for name, cls in (
        ("spectral", SpectralPropagator),
        ("cn", CrankNicolson),
        ("split", SplitOperator),
        ("rk4", RungeKutta4),
    ):
        runs[name] = evolve(cls(grid, v), psi0, 3 * period, dt, record_every=20)
    return runs


def test_unitary_schemes_conserve_the_norm(conservation):
    assert conservation["cn"].norm_drift < 1e-12
    assert conservation["split"].norm_drift < 1e-11
    assert conservation["spectral"].norm_drift < 1e-11


def test_crank_nicolson_conserves_energy_exactly(conservation):
    assert conservation["cn"].energy_drift < 1e-11
    assert conservation["spectral"].energy_drift < 1e-10


def test_split_operator_energy_oscillates_without_drift(conservation):
    e = conservation["split"].energies - conservation["split"].energies[0]
    assert np.max(np.abs(e)) > 1e-7  # not conserved
    third = e.size // 3
    # no secular trend: the running mean over each period stays near the same value
    means = [np.mean(e[i * third : (i + 1) * third]) for i in range(3)]
    assert max(means) - min(means) < 0.2 * np.max(np.abs(e))


def test_split_operator_energy_error_scales_as_dt_squared(oscillator):
    grid, v, psi0 = oscillator
    amps = []
    for n in (60, 120, 240):
        traj = evolve(SplitOperator(grid, v), psi0, 2 * np.pi, 2 * np.pi / n)
        amps.append(np.max(np.abs(traj.energies - traj.energies[0])))
    ratios = np.array(amps[:-1]) / np.array(amps[1:])
    assert np.all((ratios > 3.7) & (ratios < 4.3)), ratios


def test_rk4_loses_norm_slowly_below_its_stability_limit(conservation):
    traj = conservation["rk4"]
    assert 1e-9 < traj.norm_drift < 1e-4
    assert traj.norms[-1] < 1.0
    assert np.all(np.diff(traj.norms) <= 1e-15)


# ----------------------------------------------------------------------------- stability
def test_rk4_stability_limit_formula(oscillator):
    grid, v, _ = oscillator
    prop = RungeKutta4(grid, v)
    emax = np.max(np.linalg.eigvalsh(prop.hamiltonian().toarray()))
    assert prop.max_energy == pytest.approx(emax, rel=1e-8)
    assert prop.max_stable_dt == pytest.approx(2 * np.sqrt(2) / emax, rel=1e-8)


def test_rk4_is_stable_just_below_and_unstable_just_above_its_limit(oscillator):
    grid, v, psi0 = oscillator
    prop = RungeKutta4(grid, v)
    below = 0.95 * prop.max_stable_dt
    above = 1.05 * prop.max_stable_dt
    n_below, n_above = int(round(20 / below)), int(round(20 / above))
    assert evolve(prop, psi0, n_below * below, below, record_every=n_below).norms[-1] < 1.0 + 1e-9
    assert evolve(prop, psi0, n_above * above, above, record_every=n_above).norms[-1] > 1e3


@pytest.mark.parametrize("cls", [CrankNicolson, SplitOperator])
def test_unitary_schemes_are_stable_at_any_step(oscillator, cls):
    grid, v, psi0 = oscillator
    dt = 8 * RungeKutta4(grid, v).max_stable_dt
    n = int(round(20 / dt))
    traj = evolve(cls(grid, v), psi0, n * dt, dt, record_every=n)
    assert abs(traj.norms[-1] - 1.0) < 1e-10


# ------------------------------------------------------------- physical benchmarks
def test_free_packet_matches_the_exact_solution_and_converges_as_h_squared():
    errors = []
    for n in (249, 499, 999):
        grid = Grid1D(-30.0, 30.0, n)
        psi = gaussian_wavepacket(grid.x, -5.0, 1.0, 2.0, spacing=grid.spacing)
        out = SpectralPropagator(grid, np.zeros(n)).step(psi, 0.0, 4.0)
        errors.append(l2_distance(out, free_gaussian(grid.x, 4.0, -5.0, 1.0, 2.0), grid.spacing))
    ratios = np.array(errors[:-1]) / np.array(errors[1:])
    assert np.all((ratios > 3.7) & (ratios < 4.3)), ratios


def test_free_packet_width_follows_the_spreading_law():
    grid = Grid1D(-30.0, 30.0, 1999)
    psi = gaussian_wavepacket(grid.x, -5.0, 1.0, 2.0, spacing=grid.spacing)
    traj = evolve(SplitOperator(grid, np.zeros(grid.n_points)), psi, 8.0, 0.01, record_every=20)
    exact = free_gaussian_width(1.0, traj.times)
    assert np.max(np.abs(traj.std_x - exact) / exact) < 5e-3
    assert np.all(np.diff(traj.std_x) > 0)
    # the centre moves at v = hbar k0 / m
    assert traj.mean_x[-1] == pytest.approx(-5.0 + 2.0 * 8.0, abs=2e-2)


def test_coherent_state_oscillates_classically_and_keeps_its_width():
    grid = Grid1D(-10.0, 10.0, 399)
    v = 0.5 * grid.x**2
    psi0 = _normalised(coherent_state(grid.x, 2.0, 0.0, 1.0), grid.spacing)
    traj = evolve(SpectralPropagator(grid, v), psi0, 2 * np.pi, 2 * np.pi / 64, record_every=1)
    assert np.max(np.abs(traj.mean_x - 2.0 * np.cos(traj.times))) < 1.5e-2  # spatial O(h^2)
    assert np.max(np.abs(traj.std_x - np.sqrt(0.5))) < 5e-3
    assert fidelity(psi0, traj.final, grid.spacing) > 1 - 1e-3


def test_well_packet_returns_at_the_revival_time_and_mirrors_at_half():
    scaling = []
    for n in (799, 1599):
        grid = Grid1D(0.0, 1.0, n)
        psi = gaussian_wavepacket(grid.x, 0.5, 0.07, 15.0, spacing=grid.spacing)
        prop = SpectralPropagator(grid, np.zeros(n))
        t_rev = well_revival_time(1.0)
        scaling.append(1.0 - fidelity(psi, prop.step(psi, 0.0, t_rev), grid.spacing))
        if n == 1599:
            half = prop.step(psi, 0.0, 0.5 * t_rev)
            assert fidelity(-psi[::-1], half, grid.spacing) > 1 - 1e-4
    assert scaling[1] < 1e-4
    assert 14.0 < scaling[0] / scaling[1] < 18.0  # the infidelity falls as h^4


def test_driven_oscillator_follows_the_classical_orbit_with_second_order_error():
    f0 = 0.5

    def force(t: float) -> float:
        return f0 * np.cos(t)

    t_end = 6.0
    dev = []
    for n in (149, 299, 599):
        grid = Grid1D(-14.0, 14.0, n)
        x = grid.x
        psi0 = _normalised(coherent_state(x, 0.0, 0.0, 1.0), grid.spacing)
        traj = evolve(
            SplitOperator(grid, lambda t, x=x: 0.5 * x**2 - force(t) * x),
            psi0,
            t_end,
            0.0125,
            record_every=8,
        )
        xc, _ = classical_driven_oscillator(traj.times, 1.0, force)
        dev.append(np.max(np.abs(traj.mean_x - xc)))
    ratios = np.array(dev[:-1]) / np.array(dev[1:])
    assert np.all((ratios > 3.6) & (ratios < 4.4)), ratios
    assert dev[-1] < 5e-3


def test_time_dependent_schemes_converge_to_the_same_solution():
    grid = Grid1D(-14.0, 14.0, 299)
    x = grid.x

    def v(t: float) -> np.ndarray:
        return 0.5 * x**2 - 0.5 * np.cos(t) * x

    psi0 = _normalised(coherent_state(x, 0.0, 0.0, 1.0), grid.spacing)
    t_end = 4.0
    ref = evolve(RungeKutta4(grid, v), psi0, t_end, 0.002).final
    for cls, tolerance in ((CrankNicolson, 4e-3), (SplitOperator, 2e-4)):
        errs = [
            l2_distance(evolve(cls(grid, v), psi0, t_end, d).final, ref, grid.spacing)
            for d in (0.05, 0.025)
        ]
        assert errs[1] < tolerance
        assert 3.5 < errs[0] / errs[1] < 4.5


def test_works_in_si_units():
    units = si()
    grid = Grid1D(-2e-9, 2e-9, 399)
    omega = 2e15
    ell = np.sqrt(units.hbar / (units.mass * omega))
    v = 0.5 * units.mass * omega**2 * grid.x**2
    psi0 = _normalised(coherent_state(grid.x, 2 * ell, 0.0, omega, units), grid.spacing)
    period = 2 * np.pi / omega
    traj = evolve(CrankNicolson(grid, v, units), psi0, period, period / 400, record_every=100)
    assert traj.norm_drift < 1e-12
    assert np.max(np.abs(traj.mean_x - 2 * ell * np.cos(omega * traj.times))) < 0.02 * ell
    assert DIMENSIONLESS.hbar == 1.0
