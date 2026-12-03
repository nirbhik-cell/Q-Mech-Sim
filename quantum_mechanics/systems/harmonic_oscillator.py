r"""The quantum harmonic oscillator.

.. math:: V(x) = \tfrac12 m\omega^2 x^2

Exact solution, with the oscillator length :math:`\ell = \sqrt{\hbar/(m\omega)}` and
:math:`\xi = x/\ell`:

.. math::
    E_n = \hbar\omega\,(n + \tfrac12), \qquad
    \psi_n(x) = \frac{1}{\sqrt{2^n n!\,\sqrt\pi\,\ell}}\, H_n(\xi)\, e^{-\xi^2/2},
    \qquad n = 0, 1, 2, \dots

Quantum numbers start at **0** here (``first_quantum_number = 0``).

Numerically the problem lives on a finite box ``[-a, a]`` with ``psi = 0`` at the ends. A level
with turning point :math:`\sqrt{2n+1}\,\ell` is unaffected by the box once ``a`` is a few
oscillator lengths beyond it, because the wavefunction falls like :math:`e^{-\xi^2/2}`. The
default ``a = 10 ell`` makes the box error negligible (below double-precision rounding) for the
lowest ~30 levels.
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.systems.base import QuantumSystem1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


class HarmonicOscillator(QuantumSystem1D):
    """Particle of mass ``units.mass`` in the potential ``m omega^2 x^2 / 2``."""

    first_quantum_number = 0

    def __init__(
        self,
        omega: float = 1.0,
        units: UnitSystem = DIMENSIONLESS,
        half_width_in_ell: float = 10.0,
    ) -> None:
        super().__init__(units)
        if omega <= 0:
            raise ValueError("omega must be positive")
        if half_width_in_ell <= 0:
            raise ValueError("half_width_in_ell must be positive")
        self.omega = float(omega)
        self.half_width = half_width_in_ell * self.oscillator_length

    @property
    def oscillator_length(self) -> float:
        r""":math:`\ell = \sqrt{\hbar/(m\omega)}`, the natural length scale."""
        return float(np.sqrt(self.units.hbar / (self.units.mass * self.omega)))

    @property
    def x_min(self) -> float:
        return -self.half_width

    @property
    def x_max(self) -> float:
        return self.half_width

    @property
    def hbar_omega(self) -> float:
        """The level spacing hbar * omega."""
        return self.units.hbar * self.omega

    def potential(self, x: np.ndarray) -> np.ndarray:
        return 0.5 * self.units.mass * self.omega**2 * np.asarray(x, dtype=float) ** 2

    def analytic_energies(self, n_states: int) -> np.ndarray:
        return self.hbar_omega * (np.arange(n_states) + 0.5)

    def analytic_wavefunction(self, n: int, x: np.ndarray) -> np.ndarray:
        r"""Normalised :math:`\psi_n(x)` from the stable three-term recurrence

        .. math::
            \psi_0 = (\pi\ell^2)^{-1/4}e^{-\xi^2/2},\quad
            \psi_{k+1} = \sqrt{\tfrac{2}{k+1}}\,\xi\,\psi_k - \sqrt{\tfrac{k}{k+1}}\,\psi_{k-1}.

        This equals the Hermite-polynomial form but never forms ``H_n`` or ``n!`` separately, so it
        does not overflow at large ``n``. It is checked against ``scipy.special.eval_hermite`` in
        the tests.
        """
        if n < 0:
            raise ValueError("n must be >= 0")
        ell = self.oscillator_length
        xi = np.asarray(x, dtype=float) / ell
        prev = np.zeros_like(xi)
        curr = np.pi ** (-0.25) * np.exp(-0.5 * xi**2)
        for k in range(n):
            prev, curr = curr, np.sqrt(2.0 / (k + 1)) * xi * curr - np.sqrt(k / (k + 1)) * prev
        return curr / np.sqrt(ell)

    # --- exact moments and classical comparison -------------------------------------------------
    def exact_position_uncertainty(self, n: int) -> float:
        r""":math:`\Delta x = \ell\sqrt{n + 1/2}` (and :math:`\langle x\rangle = 0`)."""
        return self.oscillator_length * np.sqrt(n + 0.5)

    def exact_momentum_uncertainty(self, n: int) -> float:
        r""":math:`\Delta p = (\hbar/\ell)\sqrt{n + 1/2}` (and :math:`\langle p\rangle = 0`)."""
        return self.units.hbar / self.oscillator_length * np.sqrt(n + 0.5)

    def turning_point(self, n: int) -> float:
        r"""Classical turning point :math:`A_n = \sqrt{2E_n/(m\omega^2)} = \ell\sqrt{2n+1}`."""
        return self.oscillator_length * float(np.sqrt(2 * n + 1))

    def classical_density(self, n: int, x: np.ndarray) -> np.ndarray:
        r"""Classical position density at the energy :math:`E_n`.

        A classical oscillator :math:`x = A\sin\omega t` spends time :math:`dt = dx/v` in
        :math:`dx`, so :math:`P(x) = 1/(\pi\sqrt{A^2 - x^2})` for :math:`|x| < A` and zero
        outside. It diverges (integrably) at the turning points.
        """
        x = np.asarray(x, dtype=float)
        amp = self.turning_point(n)
        out = np.zeros_like(x)
        inside = np.abs(x) < amp
        out[inside] = 1.0 / (np.pi * np.sqrt(amp**2 - x[inside] ** 2))
        return out
