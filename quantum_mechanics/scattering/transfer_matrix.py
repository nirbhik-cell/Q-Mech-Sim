r"""Transfer-matrix scattering for piecewise-constant potentials.

A potential made of layers of constant height :math:`V_j` and width :math:`d_j` between two
semi-infinite leads. In each region :math:`\psi = Ae^{ikx}+Be^{-ikx}` with
:math:`k=\sqrt{2m(E-V)}/\hbar`, which is imaginary where :math:`E<V` (evanescent). Continuity of
:math:`\psi` and :math:`\psi'` at each interface, and the phase accumulated across each layer, are
chained into one :math:`2\times2` matrix :math:`M` with

.. math:: \begin{pmatrix}1\\ r\end{pmatrix} = M\begin{pmatrix}t\\ 0\end{pmatrix},
          \qquad T=\frac{k_R}{k_L}|t|^2,\quad R=|r|^2,

for a particle incident from the left. Unitarity :math:`R+T=1` is a check, not an input.

Amplitudes are referred to the left edge of each layer, so the propagation factor is
:math:`e^{\pm\kappa d}` in a barrier. That overflows for very opaque stacks; a stack with
:math:`\kappa d>300` raises an error instead of returning garbage.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem

_MAX_EXPONENT = 300.0


@dataclass(frozen=True)
class LayeredPotential:
    """Layers of constant potential between two leads, with the first layer starting at ``x0``."""

    widths: tuple[float, ...]
    heights: tuple[float, ...]
    left_height: float = 0.0
    right_height: float = 0.0
    x0: float = 0.0

    def __post_init__(self) -> None:
        if len(self.widths) != len(self.heights):
            raise ValueError("widths and heights must have the same length")
        if not self.widths:
            raise ValueError("at least one layer is required")
        if min(self.widths) <= 0:
            raise ValueError("layer widths must be positive")

    @property
    def edges(self) -> np.ndarray:
        """Interface positions, ``len(widths) + 1`` of them."""
        return self.x0 + np.concatenate([[0.0], np.cumsum(self.widths)])

    @property
    def total_width(self) -> float:
        return float(np.sum(self.widths))

    def potential(self, x: np.ndarray) -> np.ndarray:
        """V(x), point-sampled (leads outside the layers)."""
        x = np.asarray(x, dtype=float)
        out = np.where(x < self.x0, self.left_height, self.right_height).astype(float)
        edges = self.edges
        for j, v in enumerate(self.heights):
            out = np.where((x >= edges[j]) & (x < edges[j + 1]), v, out)
        return out

    def averaged_on(self, grid: Grid1D) -> np.ndarray:
        """Cell-averaged V on the grid points: exact mean of V over [x_j +- h/2].

        Leads extend to the edge of the box. Use this, not point sampling, to put a step on a grid.
        """
        h = grid.spacing
        lo, hi = grid.x - h / 2.0, grid.x + h / 2.0
        edges = self.edges
        left_part = np.clip(np.minimum(hi, edges[0]) - lo, 0.0, h)
        right_part = np.clip(hi - np.maximum(lo, edges[-1]), 0.0, h)
        total = self.left_height * left_part + self.right_height * right_part
        for j, v in enumerate(self.heights):
            overlap = np.clip(np.minimum(hi, edges[j + 1]) - np.maximum(lo, edges[j]), 0.0, None)
            total = total + v * overlap
        return total / h

    def reversed(self) -> LayeredPotential:
        """The mirror image, for reciprocity checks."""
        return LayeredPotential(
            self.widths[::-1], self.heights[::-1], self.right_height, self.left_height, self.x0
        )


def rectangular_barrier(height: float, width: float) -> LayeredPotential:
    return LayeredPotential((width,), (height,))


def double_barrier(
    barrier_height: float, barrier_width: float, well_width: float, well_height: float = 0.0
) -> LayeredPotential:
    """Two equal barriers separated by a well: the resonant-tunnelling structure."""
    return LayeredPotential(
        (barrier_width, well_width, barrier_width), (barrier_height, well_height, barrier_height)
    )


def superlattice(
    n_barriers: int, barrier_height: float, barrier_width: float, well_width: float
) -> LayeredPotential:
    """``n_barriers`` equal barriers separated by wells of ``well_width`` (zero potential)."""
    if n_barriers < 1:
        raise ValueError("n_barriers must be at least 1")
    widths: list[float] = []
    heights: list[float] = []
    for i in range(n_barriers):
        widths.append(barrier_width)
        heights.append(barrier_height)
        if i < n_barriers - 1:
            widths.append(well_width)
            heights.append(0.0)
    return LayeredPotential(tuple(widths), tuple(heights))


class Scattering(NamedTuple):
    transmission: np.ndarray
    reflection: np.ndarray
    t: np.ndarray
    r: np.ndarray


def _wavenumber(energy: np.ndarray, height: float, units: UnitSystem) -> np.ndarray:
    k = np.sqrt((2.0 * units.mass * (energy - height) / units.hbar**2).astype(complex))
    # exactly at E = V the wavenumber is 0 and 1/k blows up. Replace |k| < 1e-7 by 1e-7: the
    # equivalent energy shift is ~1e-14 (the result is smooth in E) and 1/k stays well conditioned.
    return np.where(np.abs(k) < 1e-7, 1e-7, k)


def _d(k: np.ndarray) -> np.ndarray:
    out = np.empty(k.shape + (2, 2), dtype=complex)
    out[..., 0, 0] = 1.0
    out[..., 0, 1] = 1.0
    out[..., 1, 0] = 1j * k
    out[..., 1, 1] = -1j * k
    return out


def _d_inv(k: np.ndarray) -> np.ndarray:
    out = np.empty(k.shape + (2, 2), dtype=complex)
    out[..., 0, 0] = 0.5
    out[..., 0, 1] = 0.5 / (1j * k)
    out[..., 1, 0] = 0.5
    out[..., 1, 1] = -0.5 / (1j * k)
    return out


def scatter(
    energy: np.ndarray | float,
    structure: LayeredPotential,
    units: UnitSystem = DIMENSIONLESS,
) -> Scattering:
    """Transmission and reflection for a particle incident from the left at each energy.

    Energies must exceed both lead heights so the incident and transmitted waves propagate.
    """
    e = np.atleast_1d(np.asarray(energy, dtype=float))
    lead = max(structure.left_height, structure.right_height)
    if np.any(e <= lead):
        raise ValueError("energies must exceed the lead potentials for a scattering state")

    k_left = _wavenumber(e, structure.left_height, units)
    k_right = _wavenumber(e, structure.right_height, units)

    matrix = np.broadcast_to(np.eye(2, dtype=complex), e.shape + (2, 2)).copy()
    k_prev = k_left
    for width, height in zip(structure.widths, structure.heights, strict=True):
        k = _wavenumber(e, height, units)
        if np.any(np.abs(k.imag) * width > _MAX_EXPONENT):
            raise ValueError(
                "layer too opaque for the transfer matrix (kappa*d > 300): T < exp(-600)"
            )
        matrix = matrix @ (_d_inv(k_prev) @ _d(k))
        phase = np.zeros(e.shape + (2, 2), dtype=complex)
        phase[..., 0, 0] = np.exp(-1j * k * width)
        phase[..., 1, 1] = np.exp(1j * k * width)
        matrix = matrix @ phase
        k_prev = k
    matrix = matrix @ (_d_inv(k_prev) @ _d(k_right))

    t = 1.0 / matrix[..., 0, 0]
    r = matrix[..., 1, 0] * t
    transmission = (k_right.real / k_left.real) * np.abs(t) ** 2
    return Scattering(transmission, np.abs(r) ** 2, t, r)


def transmission(
    energy: np.ndarray | float,
    structure: LayeredPotential,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    """Convenience wrapper returning only T(E)."""
    return scatter(energy, structure, units).transmission
