r"""Exact time-dependent results used as references.

None of these involve the grid, so they are independent of the propagators they validate.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from scipy.integrate import solve_ivp

from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def free_gaussian_width(
    sigma0: float, t: np.ndarray | float, units: UnitSystem = DIMENSIONLESS
) -> np.ndarray:
    r""":math:`\Delta x(t)=\sigma_0\sqrt{1+(\hbar t/2m\sigma_0^2)^2}` for a free Gaussian packet."""
    tt = np.asarray(t, dtype=float)
    return sigma0 * np.sqrt(1.0 + (units.hbar * tt / (2.0 * units.mass * sigma0**2)) ** 2)


def free_gaussian(
    x: np.ndarray,
    t: float,
    x0: float,
    sigma: float,
    k0: float = 0.0,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""Exact free-space evolution of the packet from :func:`gaussian_wavepacket`.

    With :math:`\tau = 1 + i\hbar t/(2m\sigma^2)`, :math:`v=\hbar k_0/m` and :math:`y=x-x_0`,

    .. math::
        \psi(x,t) = (2\pi\sigma^2)^{-1/4}\tau^{-1/2}
        \exp\!\Big[-\frac{(y-vt)^2}{4\sigma^2\tau} + ik_0y - \frac{i\hbar k_0^2t}{2m}\Big],

    the Galilean boost of the spreading zero-momentum packet. It is valid until the packet reaches
    a wall.
    """
    y = np.asarray(x, dtype=float) - x0
    tau = 1.0 + 1j * units.hbar * t / (2.0 * units.mass * sigma**2)
    v = units.hbar * k0 / units.mass
    phase = 1j * k0 * y - 1j * units.hbar * k0**2 * t / (2.0 * units.mass)
    return (
        (2.0 * np.pi * sigma**2) ** -0.25
        / np.sqrt(tau)
        * np.exp(-((y - v * t) ** 2) / (4.0 * sigma**2 * tau) + phase)
    )


def well_revival_time(length: float, units: UnitSystem = DIMENSIONLESS) -> float:
    r"""Full revival time :math:`T_{\rm rev}=4mL^2/(\pi\hbar)` of the infinite well.

    The energies are :math:`E_n=n^2E_1`, so every phase :math:`e^{-in^2E_1t/\hbar}` equals 1 when
    :math:`E_1 t/\hbar = 2\pi`, i.e. at :math:`t=4mL^2/(\pi\hbar)`, whatever the initial state.
    """
    return 4.0 * units.mass * length**2 / (np.pi * units.hbar)


def coherent_state(
    x: np.ndarray,
    x_center: float,
    p_center: float,
    omega: float,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""Gaussian with the oscillator width :math:`\ell=\sqrt{\hbar/m\omega}`, centred at
    :math:`(x_c,p_c)` in phase space. Up to a global phase it is the exact coherent state."""
    ell = np.sqrt(units.hbar / (units.mass * omega))
    y = np.asarray(x, dtype=float) - x_center
    return (np.pi * ell**2) ** -0.25 * np.exp(
        -(y**2) / (2.0 * ell**2) + 1j * p_center * y / units.hbar
    )


def classical_driven_oscillator(
    times: np.ndarray,
    omega: float,
    force: Callable[[float], float],
    x0: float = 0.0,
    p0: float = 0.0,
    units: UnitSystem = DIMENSIONLESS,
) -> tuple[np.ndarray, np.ndarray]:
    r"""Classical :math:`(x(t),p(t))` for :math:`\ddot x=-\omega^2x+F(t)/m`, integrated to
    :math:`10^{-12}` relative tolerance.

    For a quadratic potential plus a force linear in x, Ehrenfest's theorem is exact:
    :math:`\langle x\rangle(t)` and :math:`\langle p\rangle(t)` follow the classical orbit, and a
    coherent state stays coherent. This is the exact reference for a time-dependent Hamiltonian.
    """
    m = units.mass

    def rhs(t: float, y: np.ndarray) -> list[float]:
        return [y[1] / m, -m * omega**2 * y[0] + force(t)]

    sol = solve_ivp(
        rhs,
        (0.0, float(times[-1])),
        [x0, p0],
        t_eval=times,
        rtol=1e-12,
        atol=1e-13,
        method="DOP853",
    )
    return sol.y[0], sol.y[1]
