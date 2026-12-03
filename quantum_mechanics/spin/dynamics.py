r"""Spin in a magnetic field: Larmor precession, Rabi oscillations and time-dependent integrators.

Every Hamiltonian here is written :math:`H=\tfrac\hbar2\,\boldsymbol\omega(t)\cdot
\boldsymbol\sigma`, so that :math:`\boldsymbol\omega` is the precession vector: the Bloch vector
obeys
:math:`\dot{\mathbf s}=\boldsymbol\omega\times\mathbf s`. For a particle with gyromagnetic ratio
:math:`\gamma` in a field :math:`\mathbf B`, :math:`H=-\gamma\,\mathbf B\cdot\mathbf S` gives
:math:`\boldsymbol\omega=-\gamma\mathbf B`.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from quantum_mechanics.constants import ELECTRON_G_FACTOR, ELECTRON_MASS, ELEMENTARY_CHARGE
from quantum_mechanics.spin.operators import (
    IDENTITY,
    PAULI,
    SIGMA_X,
    SIGMA_Y,
    SIGMA_Z,
    bloch_vector,
    normalise,
    pauli_vector,
)
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem

HamiltonianFunction = Callable[[float], np.ndarray]


def electron_gyromagnetic_ratio() -> float:
    r"""Electron :math:`|\gamma_e|=g_e e/2m_e` in rad/(s T), about :math:`1.76\times10^{11}`."""
    return ELECTRON_G_FACTOR * ELEMENTARY_CHARGE / (2.0 * ELECTRON_MASS)


def precession_hamiltonian(
    omega: np.ndarray | tuple[float, float, float], units: UnitSystem = DIMENSIONLESS
) -> np.ndarray:
    r""":math:`H=\tfrac\hbar2\,\boldsymbol\omega\cdot\boldsymbol\sigma`, in energy units."""
    w = np.asarray(omega, dtype=float)
    if w.shape != (3,):
        raise ValueError("omega must have three components")
    return 0.5 * units.hbar * (w[0] * SIGMA_X + w[1] * SIGMA_Y + w[2] * SIGMA_Z)


def precession_propagator(omega: np.ndarray | tuple[float, float, float], t: float) -> np.ndarray:
    r"""Exact propagator for :math:`H=\tfrac\hbar2\boldsymbol\omega\cdot\boldsymbol\sigma`.

    :math:`U=e^{-iHt/\hbar}=\cos\frac{|\omega|t}2-i\,\hat\omega\cdot\sigma\,\sin\frac{|\omega|t}2`."""
    w = np.asarray(omega, dtype=float)
    mag = float(np.linalg.norm(w))
    if mag == 0.0:
        return IDENTITY.copy()
    return np.cos(mag * t / 2) * IDENTITY - 1j * np.sin(mag * t / 2) * pauli_vector(w)


def larmor_bloch_vector(
    s0: np.ndarray, omega: np.ndarray | tuple[float, float, float], t: float
) -> np.ndarray:
    r"""Exact Bloch vector after time ``t``.

    ``s0`` is rotated about :math:`\hat\omega` by :math:`|\omega|t` (Rodrigues' formula),
    the solution
    of :math:`\dot{\mathbf s}=\boldsymbol\omega\times\mathbf s`."""
    w = np.asarray(omega, dtype=float)
    mag = float(np.linalg.norm(w))
    s = np.asarray(s0, dtype=float)
    if mag == 0.0:
        return s.copy()
    k = w / mag
    a = mag * t
    return s * np.cos(a) + np.cross(k, s) * np.sin(a) + k * (k @ s) * (1.0 - np.cos(a))


def rabi_frequency(detuning: float, coupling: float) -> float:
    r""":math:`\Omega=\sqrt{\Delta^2+\omega_1^2}`, the generalised Rabi frequency."""
    return float(np.hypot(detuning, coupling))


def rabi_probability(t: np.ndarray | float, detuning: float, coupling: float) -> np.ndarray:
    r"""Probability of the spin having flipped after time ``t`` starting from spin up,

    .. math:: P_\downarrow(t)=\frac{\omega_1^2}{\Omega^2}\sin^2\frac{\Omega t}{2},\qquad
              \Omega=\sqrt{\Delta^2+\omega_1^2}.

    Exact for the rotating-field Hamiltonian of :func:`rotating_field_hamiltonian`.
    """
    omega_gen = rabi_frequency(detuning, coupling)
    if omega_gen == 0.0:
        return np.zeros_like(np.asarray(t, dtype=float))
    return (coupling / omega_gen) ** 2 * np.sin(omega_gen * np.asarray(t, dtype=float) / 2) ** 2


def rotating_field_hamiltonian(
    omega0: float,
    coupling: float,
    drive: float,
    units: UnitSystem = DIMENSIONLESS,
) -> HamiltonianFunction:
    r"""Static field along z plus a transverse field rotating at the drive frequency.

    .. math:: H(t)=\tfrac\hbar2\big[\omega_0\sigma_z+\omega_1(\cos\omega t\,\sigma_x
              +\sin\omega t\,\sigma_y)\big]

    The transverse field has magnitude :math:`\omega_1` and rotates in the xy plane at the
    drive frequency :math:`\omega`. The detuning is :math:`\Delta=\omega_0-\omega`."""

    def hamiltonian(t: float) -> np.ndarray:
        return (
            0.5
            * units.hbar
            * (
                omega0 * SIGMA_Z
                + coupling * (np.cos(drive * t) * SIGMA_X + np.sin(drive * t) * SIGMA_Y)
            )
        )

    return hamiltonian


def rabi_state(
    t: float, omega0: float, coupling: float, drive: float, psi0: np.ndarray | None = None
) -> np.ndarray:
    r"""Exact state for the rotating-field Hamiltonian: in the frame rotating with the drive,
    :math:`H'=\tfrac\hbar2(\Delta\sigma_z+\omega_1\sigma_x)` is static, so
    :math:`\psi(t)=e^{-i\omega t\sigma_z/2}\,e^{-iH't/\hbar}\psi_0`."""
    start = np.array([1, 0], dtype=complex) if psi0 is None else normalise(psi0)
    inner = precession_propagator((coupling, 0.0, omega0 - drive), t)
    frame = precession_propagator((0.0, 0.0, drive), t)
    return frame @ inner @ start


def exponential(hamiltonian: np.ndarray, dt: float, hbar: float = 1.0) -> np.ndarray:
    r""":math:`e^{-iH\,dt/\hbar}` for any 2x2 Hermitian ``H``, in closed form.

    Writing :math:`H=c\,\mathbb 1+\mathbf a\cdot\sigma`, the result is
    :math:`e^{-ic\,dt/\hbar}\,[\cos(|a|dt/\hbar)-i\hat a\cdot\sigma\sin(|a|dt/\hbar)]`.
    """
    c = 0.5 * np.trace(hamiltonian).real
    a = np.array([0.5 * np.trace(s @ hamiltonian).real for s in PAULI])
    mag = float(np.linalg.norm(a))
    phase = np.exp(-1j * c * dt / hbar)
    if mag == 0.0:
        return phase * IDENTITY
    arg = mag * dt / hbar
    return phase * (
        np.cos(arg) * IDENTITY
        - 1j * np.sin(arg) * (a[0] * SIGMA_X + a[1] * SIGMA_Y + a[2] * SIGMA_Z) / mag
    )


@dataclass(frozen=True)
class SpinTrajectory:
    """States and Bloch vectors at the ends of the steps (``n_steps + 1`` samples)."""

    times: np.ndarray
    states: np.ndarray
    bloch: np.ndarray

    @property
    def norm_error(self) -> float:
        return float(np.max(np.abs(np.linalg.norm(self.states, axis=1) - 1.0)))


def _constant(matrix: np.ndarray) -> HamiltonianFunction:
    return lambda _t: matrix


def evolve_spin(
    hamiltonian: HamiltonianFunction | np.ndarray,
    psi0: np.ndarray,
    t_final: float,
    n_steps: int,
    method: str = "magnus4",
    units: UnitSystem = DIMENSIONLESS,
) -> SpinTrajectory:
    r"""Integrate :math:`i\hbar\dot\psi=H(t)\psi` with ``n_steps`` equal steps.

    ``method``:

    * ``"midpoint"``: :math:`\psi\to e^{-iH(t+h/2)h/\hbar}\psi`, second order.
    * ``"magnus4"``: fourth-order Magnus expansion with two Gauss points,
      :math:`\Omega=\tfrac h2(A_1+A_2)-\tfrac{\sqrt3}{12}h^2[A_1,A_2]`, :math:`A=-iH/\hbar`.

    Both advance by the exponential of a Hermitian matrix, so the norm is conserved to rounding
    whatever the step. A constant matrix may be given instead of a function.
    """
    if n_steps < 1 or t_final <= 0:
        raise ValueError("n_steps must be positive and t_final > 0")
    if method not in ("midpoint", "magnus4"):
        raise ValueError("method must be 'midpoint' or 'magnus4'")
    h_of_t: HamiltonianFunction = (
        hamiltonian if callable(hamiltonian) else _constant(np.asarray(hamiltonian, dtype=complex))
    )
    hbar = units.hbar
    dt = t_final / n_steps
    psi = normalise(psi0)
    times = np.linspace(0.0, t_final, n_steps + 1)
    states = np.empty((n_steps + 1, 2), dtype=complex)
    states[0] = psi
    shift = np.sqrt(3.0) / 6.0
    for k in range(n_steps):
        t = times[k]
        if method == "midpoint":
            u = exponential(h_of_t(t + 0.5 * dt), dt, hbar)
        else:
            a1 = -1j * h_of_t(t + (0.5 - shift) * dt) / hbar
            a2 = -1j * h_of_t(t + (0.5 + shift) * dt) / hbar
            omega = 0.5 * dt * (a1 + a2) - (np.sqrt(3.0) / 12.0) * dt**2 * (a1 @ a2 - a2 @ a1)
            h_eff = 1j * hbar * omega / dt  # Hermitian, so exp(Omega) = exponential(h_eff, dt)
            u = exponential(h_eff, dt, hbar)
        psi = u @ psi
        states[k + 1] = psi
    bloch = np.array([bloch_vector(s) for s in states])
    return SpinTrajectory(times=times, states=states, bloch=bloch)
