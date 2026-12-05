r"""The finite square well.

.. math:: V(x) = -V_0 \;(|x| < a), \qquad V(x) = 0 \;(|x| > a)

Bound states have :math:`-V_0 < E < 0`. With

.. math::
    k = \sqrt{2m(E+V_0)}/\hbar, \quad \kappa = \sqrt{-2mE}/\hbar, \quad z = ka, \quad
    z_0 = \frac{a}{\hbar}\sqrt{2mV_0},

so that :math:`\kappa a = \sqrt{z_0^2 - z^2}`, matching :math:`\psi` and :math:`\psi'` at
:math:`x=\pm a` gives two families:

.. math::
    \text{even: } z\tan z = \sqrt{z_0^2 - z^2}, \qquad
    \text{odd: } -z\cot z = \sqrt{z_0^2 - z^2}.

They are solved here in the pole-free forms :math:`z\sin z - w\cos z = 0` and
:math:`z\cos z + w\sin z = 0` with :math:`w = \sqrt{z_0^2-z^2}`, each bracketed in one interval
of width :math:`\pi/2` and solved with Brent's method. The number of bound states is
:math:`\lceil 2z_0/\pi\rceil` and there is always at least one (even) state in one dimension.

Quantum numbers start at 1 (``first_quantum_number = 1``): odd ``n`` is even parity, even ``n`` is
odd parity, exactly as in the infinite well that this system reduces to as :math:`V_0\to\infty`.

Numerically the problem lives on a finite box ``[-X, X]`` with ``psi = 0`` at the ends. A bound
state decays as :math:`e^{-\kappa|x|}`, so the box shifts its energy by a relative amount of
order :math:`e^{-2\kappa(X-a)}`. The default box takes :math:`X - a = 12/\kappa` for the most
weakly bound state, but never more than :math:`X = 40a`. A state very close to the top of the
well does not fit in that box and its computed energy is badly wrong; ``solve`` then warns.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq

from quantum_mechanics.numerical.eigensolvers import EigenResult, Method
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.systems.base import QuantumSystem1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


class FiniteSquareWell(QuantumSystem1D):
    """Particle in a well of depth ``depth`` (V0) and half-width ``half_width`` (a)."""

    first_quantum_number = 1

    def __init__(
        self,
        half_width: float = 1.0,
        depth: float = 50.0,
        units: UnitSystem = DIMENSIONLESS,
        box_half_width: float | None = None,
    ) -> None:
        super().__init__(units)
        if half_width <= 0:
            raise ValueError("half_width must be positive")
        if depth <= 0:
            raise ValueError("depth must be positive")
        self.half_width = float(half_width)
        self.depth = float(depth)
        self._roots: np.ndarray | None = None
        if box_half_width is None:
            box_half_width = self._default_box()
        if box_half_width <= self.half_width:
            raise ValueError("box_half_width must exceed the well half-width")
        self.box_half_width = float(box_half_width)

    # --- dimensionless parameters ------------------------------------------------------------
    @property
    def z0(self) -> float:
        r""":math:`z_0 = (a/\hbar)\sqrt{2mV_0}`, the single parameter that fixes the spectrum."""
        return self.half_width * np.sqrt(2.0 * self.units.mass * self.depth) / self.units.hbar

    @property
    def n_bound(self) -> int:
        r"""Number of bound states, :math:`\lceil 2z_0/\pi\rceil`."""
        return int(np.ceil(2.0 * self.z0 / np.pi))

    @property
    def x_min(self) -> float:
        return -self.box_half_width

    @property
    def x_max(self) -> float:
        return self.box_half_width

    def potential(self, x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        return np.where(np.abs(x) < self.half_width, -self.depth, 0.0)

    def grid_potential(self, grid: Grid1D) -> np.ndarray:
        r"""Cell-averaged potential: the exact mean of :math:`V` over :math:`[x_j\pm h/2]`.

        Point sampling a step gives an error of order :math:`h` that jumps about with the position
        of the edge between grid points. The cell average is second order for any alignment.
        """
        h = grid.spacing
        lo, hi = grid.x - h / 2, grid.x + h / 2
        overlap = np.clip(
            np.minimum(hi, self.half_width) - np.maximum(lo, -self.half_width), 0, None
        )
        return -self.depth * overlap / h

    def solve(
        self, n_points: int, n_states: int = 5, method: Method = "sparse", tol: float = 0.0
    ) -> EigenResult:
        """As the base class, with a warning if the box is too small for a requested state."""
        highest = min(n_states, self.n_bound)
        decay = np.exp(-2.0 * self.decay_constant(highest) * (self.x_max - self.half_width))
        if decay > 1e-6:
            warnings.warn(
                f"state {highest} is weakly bound and has not decayed at the edge of the box "
                f"(exp(-2 kappa (X - a)) = {decay:.1e}); pass a larger box_half_width",
                stacklevel=2,
            )
        return super().solve(n_points, n_states=n_states, method=method, tol=tol)

    # --- exact solution ----------------------------------------------------------------------
    def roots(self) -> np.ndarray:
        """All roots ``z`` of the matching conditions, ascending (cached)."""
        if self._roots is not None:
            return self._roots
        z0 = self.z0

        def w(z: float) -> float:
            return float(np.sqrt(max(z0 * z0 - z * z, 0.0)))

        def even(z: float) -> float:
            return z * np.sin(z) - w(z) * np.cos(z)

        def odd(z: float) -> float:
            return z * np.cos(z) + w(z) * np.sin(z)

        roots: list[float] = []
        k = 0
        while k * np.pi < z0:
            lo, hi = k * np.pi, min(k * np.pi + np.pi / 2, z0)
            roots.append(brentq(even, lo, hi, xtol=1e-14, rtol=1e-14))
            lo, hi = k * np.pi + np.pi / 2, min((k + 1) * np.pi, z0)
            if lo < z0:
                roots.append(brentq(odd, lo, hi, xtol=1e-14, rtol=1e-14))
            k += 1
        self._roots = np.array(sorted(roots))
        return self._roots

    def _default_box(self) -> float:
        """Box half-width so the weakest bound state fits (probability :math:`e^{-24}` at the wall).

        Clipped to between ``3a`` and ``40a``, so a state at the threshold cannot demand an
        unbounded box.
        """
        z = self.roots()[-1]
        kappa = np.sqrt(max(self.z0**2 - z**2, 1e-30)) / self.half_width
        wanted = self.half_width + 12.0 / kappa
        return float(np.clip(wanted, 3.0 * self.half_width, 40.0 * self.half_width))

    def analytic_energies(self, n_states: int) -> np.ndarray:
        r""":math:`E_n = \hbar^2 z_n^2/(2ma^2) - V_0`, ascending. At most ``n_bound`` exist."""
        roots = self.roots()
        if n_states > len(roots):
            raise ValueError(f"only {len(roots)} bound states exist, requested {n_states}")
        z = roots[:n_states]
        return self.units.hbar**2 * z**2 / (2.0 * self.units.mass * self.half_width**2) - self.depth

    def decay_constant(self, n: int) -> float:
        r""":math:`\kappa_n = \sqrt{-2mE_n}/\hbar`, the inverse penetration depth of state ``n``."""
        energy = self.analytic_energies(n)[n - 1]
        return float(np.sqrt(-2.0 * self.units.mass * energy) / self.units.hbar)

    def penetration_depth(self, n: int) -> float:
        r""":math:`1/\kappa_n`: the distance over which the outside amplitude falls by e."""
        return 1.0 / self.decay_constant(n)

    def _normalisation(self, n: int) -> tuple[float, float, float]:
        r"""For state ``n`` with :math:`A=1`: its root ``z``, the integral of :math:`|\psi|^2`
        outside the well and the integral over the whole line."""
        a = self.half_width
        z = self.roots()[n - 1]
        k = z / a
        kappa = np.sqrt(max(self.z0**2 - z**2, 0.0)) / a
        if n % 2 == 1:
            outside = np.cos(z) ** 2 / kappa
            total = a + np.sin(2 * z) / (2 * k) + outside
        else:
            outside = np.sin(z) ** 2 / kappa
            total = a - np.sin(2 * z) / (2 * k) + outside
        return z, outside, total

    def analytic_wavefunction(self, n: int, x: np.ndarray) -> np.ndarray:
        """Exact normalised bound state ``n`` (1 is the ground state) on the whole line."""
        roots = self.roots()
        if not 1 <= n <= len(roots):
            raise ValueError(f"n must be between 1 and {len(roots)}")
        x = np.asarray(x, dtype=float)
        a = self.half_width
        z, _, norm2 = self._normalisation(n)
        k = z / a
        kappa = np.sqrt(max(self.z0**2 - z**2, 0.0)) / a
        out = np.empty_like(x)
        inside = np.abs(x) < a
        if n % 2 == 1:  # even parity
            out[inside] = np.cos(k * x[inside])
            out[~inside] = np.cos(z) * np.exp(-kappa * (np.abs(x[~inside]) - a))
        else:
            out[inside] = np.sin(k * x[inside])
            out[~inside] = (
                np.sign(x[~inside]) * np.sin(z) * np.exp(-kappa * (np.abs(x[~inside]) - a))
            )
        return out / np.sqrt(norm2)

    def infinite_well_energies(self, n_states: int) -> np.ndarray:
        r"""Infinite-well levels of the same width, :math:`n^2\pi^2\hbar^2/(8ma^2)`, measured from
        the well bottom, for comparison with :math:`E_n + V_0`."""
        n = np.arange(1, n_states + 1)
        return n**2 * np.pi**2 * self.units.hbar**2 / (8.0 * self.units.mass * self.half_width**2)

    def probability_outside(self, n: int) -> float:
        r"""Exact probability of finding the particle outside the well (classically forbidden).

        Even states: :math:`\cos^2 z/\kappa / N`; odd: :math:`\sin^2 z/\kappa / N`, with the
        normalisation :math:`N` used in :meth:`analytic_wavefunction`.
        """
        _, outside, total = self._normalisation(n)
        return float(outside / total)
