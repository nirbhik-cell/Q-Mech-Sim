"""Grid-refinement studies: error versus grid spacing and the observed order of convergence."""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from quantum_mechanics.numerical.eigensolvers import Method
from quantum_mechanics.systems.base import QuantumSystem1D


@dataclass(frozen=True)
class ConvergenceStudy:
    """Results of solving one system on a sequence of grids.

    ``errors[i, k]`` is the relative error of level k on grid i. ``orders[k]`` is the slope of
    log(error) against log(h) for level k, a least-squares estimate of the convergence order.
    """

    n_points: np.ndarray
    spacings: np.ndarray
    errors: np.ndarray
    orders: np.ndarray
    solve_seconds: np.ndarray
    method: str

    def to_dict(self) -> dict:
        return {
            "method": self.method,
            "n_points": self.n_points.tolist(),
            "spacings": self.spacings.tolist(),
            "relative_errors": self.errors.tolist(),
            "observed_orders": self.orders.tolist(),
            "solve_seconds": self.solve_seconds.tolist(),
        }


def observed_order(spacings: np.ndarray, errors: np.ndarray) -> float:
    """Least-squares slope of log(errors) vs log(spacings)."""
    mask = errors > 0
    if mask.sum() < 2:
        raise ValueError("need at least two non-zero errors to estimate an order")
    slope, _ = np.polyfit(np.log(spacings[mask]), np.log(errors[mask]), 1)
    return float(slope)


def energy_convergence(
    system: QuantumSystem1D,
    n_points_list: list[int] | np.ndarray,
    n_states: int = 5,
    method: Method = "sparse",
) -> ConvergenceStudy:
    """Solve ``system`` on each grid size and compare energies with the exact values."""
    n_points = np.asarray(n_points_list, dtype=int)
    if n_points.size < 2:
        raise ValueError("need at least two grid sizes")
    spacings = np.empty(n_points.size)
    errors = np.empty((n_points.size, n_states))
    seconds = np.empty(n_points.size)
    for i, n in enumerate(n_points):
        t0 = time.perf_counter()
        result = system.solve(int(n), n_states=n_states, method=method)
        seconds[i] = time.perf_counter() - t0
        spacings[i] = result.grid.spacing
        errors[i] = system.relative_energy_errors(result)
    orders = np.array([observed_order(spacings, errors[:, k]) for k in range(n_states)])
    return ConvergenceStudy(n_points, spacings, errors, orders, seconds, method)
