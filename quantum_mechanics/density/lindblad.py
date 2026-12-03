r"""Open-system dynamics: the Lindblad master equation and the Bloch equations.

.. math::
    \dot\rho=-\frac i\hbar[H,\rho]+\sum_k\gamma_k\Big(L_k\rho L_k^\dagger-\tfrac12\{L_k^\dagger
    L_k,\rho\}\Big).

For a time-independent generator the equation is solved exactly by the matrix exponential of the
superoperator acting on the column-stacked density matrix.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import scipy.linalg as la

from quantum_mechanics.spin.operators import PAULI
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem

SIGMA_MINUS = np.array([[0, 0], [1, 0]], dtype=complex)  # |down><up|
SIGMA_PLUS = SIGMA_MINUS.conj().T


def vectorise(rho: np.ndarray) -> np.ndarray:
    """Column-stacking vectorisation, so that vec(A rho B) = (B^T kron A) vec(rho)."""
    return np.asarray(rho, dtype=complex).reshape(-1, order="F")


def unvectorise(vec: np.ndarray, dim: int) -> np.ndarray:
    return np.asarray(vec, dtype=complex).reshape(dim, dim, order="F")


def lindbladian(
    hamiltonian: np.ndarray,
    jumps: Sequence[tuple[float, np.ndarray]] = (),
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""The :math:`d^2\times d^2` superoperator of the master equation.

    ``jumps`` is a list of ``(rate, L)`` pairs with rates >= 0 (in inverse time)."""
    h = np.asarray(hamiltonian, dtype=complex)
    d = h.shape[0]
    if h.shape != (d, d):
        raise ValueError("the Hamiltonian must be square")
    eye = np.eye(d, dtype=complex)
    out = -1j / units.hbar * (np.kron(eye, h) - np.kron(h.T, eye))
    for rate, op in jumps:
        if rate < 0:
            raise ValueError("jump rates must be non-negative")
        lop = np.asarray(op, dtype=complex)
        ldl = lop.conj().T @ lop
        out = out + rate * (
            np.kron(lop.conj(), lop) - 0.5 * np.kron(eye, ldl) - 0.5 * np.kron(ldl.T, eye)
        )
    return out


def evolve_density(rho0: np.ndarray, superoperator: np.ndarray, t: float) -> np.ndarray:
    r"""Exact :math:`\rho(t)=\exp(\mathcal L t)\rho_0`."""
    d = np.asarray(rho0).shape[0]
    return unvectorise(la.expm(superoperator * t) @ vectorise(rho0), d)


def evolve_density_series(
    rho0: np.ndarray, superoperator: np.ndarray, times: np.ndarray
) -> np.ndarray:
    """States at the (increasing, non-negative) ``times``, shape ``(len(times), d, d)``.

    One exponential is formed for the first interval and reused, so uniform grids are cheap; for
    non-uniform ones each interval is exponentiated."""
    t = np.asarray(times, dtype=float)
    d = np.asarray(rho0).shape[0]
    out = np.empty((t.size, d, d), dtype=complex)
    vec = vectorise(rho0)
    prev = 0.0
    cache: dict[float, np.ndarray] = {}
    for i, ti in enumerate(t):
        dt = round(float(ti - prev), 14)
        if dt < 0:
            raise ValueError("times must be non-decreasing")
        if dt not in cache:
            cache[dt] = la.expm(superoperator * dt)
        vec = cache[dt] @ vec
        out[i] = unvectorise(vec, d)
        prev = float(ti)
    return out


def steady_state(superoperator: np.ndarray) -> np.ndarray:
    """Density matrix in the null space of the generator (assumes it is unique)."""
    d = int(round(np.sqrt(superoperator.shape[0])))
    _, s, vh = np.linalg.svd(superoperator)
    if s[-2] < 1e-10 * max(s[0], 1.0):
        raise ValueError("the steady state is not unique")
    rho = unvectorise(vh[-1].conj(), d)
    rho = rho / np.trace(rho)
    return 0.5 * (rho + rho.conj().T)


def relaxation_jumps(
    t1: float, t2: float, equilibrium: float = -1.0
) -> list[tuple[float, np.ndarray]]:
    r"""Jump operators for a qubit with longitudinal time ``t1`` and transverse time ``t2``.

    ``equilibrium`` is the steady-state value of :math:`\langle\sigma_z\rangle` (-1 at zero
    temperature, 0 at infinite temperature). The rates are :math:`\Gamma_\downarrow=(1-s_{\rm
    eq})/2T_1`, :math:`\Gamma_\uparrow=(1+s_{\rm eq})/2T_1` and a pure-dephasing rate
    :math:`\Gamma_\varphi=1/T_2-1/2T_1`, which must be non-negative (:math:`T_2\le2T_1`)."""
    if t1 <= 0 or t2 <= 0:
        raise ValueError("t1 and t2 must be positive")
    if not -1.0 <= equilibrium <= 1.0:
        raise ValueError("equilibrium must lie in [-1, 1]")
    gamma_phi = 1.0 / t2 - 0.5 / t1
    if gamma_phi < -1e-12:
        raise ValueError("t2 cannot exceed 2 t1")
    jumps = [
        ((1.0 - equilibrium) / (2.0 * t1), SIGMA_MINUS),
        ((1.0 + equilibrium) / (2.0 * t1), SIGMA_PLUS),
        (max(gamma_phi, 0.0) / 2.0, PAULI[2]),
    ]
    return [(r, op) for r, op in jumps if r > 0]


def bloch_equations(
    omega: np.ndarray | Sequence[float], t1: float, t2: float, equilibrium: float = -1.0
) -> tuple[np.ndarray, np.ndarray]:
    r"""The Bloch equations :math:`\dot{\mathbf s}=M\mathbf s+\mathbf b`.

    .. math::
        \dot{\mathbf s}=\boldsymbol\omega\times\mathbf s
        -\Big(\frac{s_x}{T_2},\frac{s_y}{T_2},\frac{s_z-s_{\rm eq}}{T_1}\Big).

    Derived independently of the Lindblad form; the tests show the two agree."""
    w = np.asarray(omega, dtype=float)
    cross = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    m = cross - np.diag([1.0 / t2, 1.0 / t2, 1.0 / t1])
    b = np.array([0.0, 0.0, equilibrium / t1])
    return m, b


def bloch_solution(
    s0: np.ndarray | Sequence[float],
    omega: np.ndarray | Sequence[float],
    t1: float,
    t2: float,
    t: float,
    equilibrium: float = -1.0,
) -> np.ndarray:
    r"""Exact solution of the Bloch equations by exponentiating the affine system."""
    m, b = bloch_equations(omega, t1, t2, equilibrium)
    aug = np.zeros((4, 4))
    aug[:3, :3] = m
    aug[:3, 3] = b
    out = la.expm(aug * t) @ np.append(np.asarray(s0, dtype=float), 1.0)
    return out[:3]
