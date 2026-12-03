import numpy as np
import pytest

from quantum_mechanics.numerical.eigensolvers import fix_sign, normalise
from quantum_mechanics.observables import norm_squared
from quantum_mechanics.systems import InfiniteSquareWell


@pytest.mark.parametrize("length", [1.0, 3.7])
def test_numerical_states_normalised(length):
    w = InfiniteSquareWell(length=length)
    r = w.solve(500, n_states=5)
    for k in range(5):
        assert norm_squared(r.states[:, k], r.grid.spacing) == pytest.approx(1.0, abs=1e-12)


def test_analytic_states_normalised_by_quadrature():
    w = InfiniteSquareWell(length=2.0)
    x = np.linspace(0, 2.0, 20001)
    for n in (1, 2, 5):
        assert np.trapezoid(w.analytic_wavefunction(n, x) ** 2, x) == pytest.approx(1.0, abs=1e-9)


def test_normalise_helper_handles_complex():
    psi = np.array([[1 + 1j], [2 - 1j], [0.5j]])
    out = normalise(psi, 0.1)
    assert norm_squared(out[:, 0], 0.1) == pytest.approx(1.0)


def test_fix_sign_makes_first_lobe_positive():
    v = np.array([[-1.0, 1.0], [-2.0, 3.0], [-1.0, 1.0]])
    out = fix_sign(v)
    assert out[0, 0] > 0 and out[0, 1] > 0
    # sign flip leaves the density unchanged
    assert np.allclose(np.abs(out), np.abs(v))


def test_probability_density_integrates_to_one_with_walls():
    w = InfiniteSquareWell()
    r = w.solve(400, n_states=3)
    xw = r.grid.x_with_walls
    full = r.grid.pad_with_walls(r.states)
    for k in range(3):
        assert np.trapezoid(full[:, k] ** 2, xw) == pytest.approx(1.0, abs=1e-9)
