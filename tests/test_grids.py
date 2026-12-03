import numpy as np
import pytest

from quantum_mechanics.numerical.finite_difference import (
    first_derivative_matrix,
    second_derivative_matrix,
)
from quantum_mechanics.numerical.grids import Grid1D


def test_spacing_and_interior_points():
    g = Grid1D(0.0, 1.0, 9)
    assert g.spacing == pytest.approx(0.1)
    assert g.x.size == 9
    assert g.x[0] == pytest.approx(0.1)
    assert g.x[-1] == pytest.approx(0.9)


def test_walls_are_excluded_and_padding_restores_them():
    g = Grid1D(-1.0, 1.0, 7)
    assert g.x_with_walls[0] == -1.0 and g.x_with_walls[-1] == 1.0
    assert np.all(g.x > -1.0) and np.all(g.x < 1.0)
    padded = g.pad_with_walls(np.ones(7))
    assert padded.shape == (9,) and padded[0] == 0 and padded[-1] == 0


@pytest.mark.parametrize("args", [(1.0, 1.0, 10), (0.0, 1.0, 2)])
def test_invalid_grids_rejected(args):
    with pytest.raises(ValueError):
        Grid1D(*args)


def test_second_derivative_exact_on_quadratic_in_interior():
    g = Grid1D(0.0, 1.0, 50)
    D2 = second_derivative_matrix(g.n_points, g.spacing)
    out = D2 @ (g.x**2)
    # interior rows are exact for a quadratic; the end rows see the Dirichlet zero instead
    assert np.allclose(out[1:-1], 2.0)


def test_second_derivative_is_second_order_on_sine():
    errs = []
    for n in (50, 100, 200):
        g = Grid1D(0.0, np.pi, n)
        D2 = second_derivative_matrix(n, g.spacing)
        errs.append(np.max(np.abs(D2 @ np.sin(g.x) + np.sin(g.x))))
    # halving h should divide the error by ~4
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=0.1)
    assert errs[1] / errs[2] == pytest.approx(4.0, rel=0.1)


def test_operator_symmetry_properties():
    D2 = second_derivative_matrix(20, 0.1).toarray()
    D1 = first_derivative_matrix(20, 0.1).toarray()
    assert np.allclose(D2, D2.T)
    assert np.allclose(D1, -D1.T)
