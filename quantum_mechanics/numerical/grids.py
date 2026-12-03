"""Uniform spatial grids with Dirichlet (hard-wall) boundaries."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Grid1D:
    """Interior points of a uniform grid on [x_min, x_max] with psi = 0 at both ends.

    With ``n_points`` interior points the spacing is ``h = (x_max - x_min) / (n_points + 1)``
    and the points are ``x_j = x_min + j h`` for ``j = 1 .. n_points``. The wall positions
    (where psi is fixed to zero) are *not* unknowns, so they are not in ``x``.
    """

    x_min: float
    x_max: float
    n_points: int

    def __post_init__(self) -> None:
        if not self.x_max > self.x_min:
            raise ValueError("x_max must be greater than x_min")
        if self.n_points < 3:
            raise ValueError("n_points must be at least 3")

    @property
    def length(self) -> float:
        return self.x_max - self.x_min

    @property
    def spacing(self) -> float:
        return self.length / (self.n_points + 1)

    @property
    def x(self) -> np.ndarray:
        """Interior grid points, shape (n_points,)."""
        return self.x_min + self.spacing * np.arange(1, self.n_points + 1)

    @property
    def x_with_walls(self) -> np.ndarray:
        """Grid including the two boundary points, shape (n_points + 2,)."""
        return np.linspace(self.x_min, self.x_max, self.n_points + 2)

    def pad_with_walls(self, psi: np.ndarray) -> np.ndarray:
        """Append the boundary zeros to interior values (along the first axis)."""
        zeros = np.zeros((1,) + psi.shape[1:], dtype=psi.dtype)
        return np.concatenate([zeros, psi, zeros], axis=0)
