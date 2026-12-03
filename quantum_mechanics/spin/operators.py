r"""Spin-1/2: Pauli algebra, states on the Bloch sphere, measurement.

A spin-1/2 state is a two-component complex vector in the basis
:math:`\{|{\uparrow}\rangle,|{\downarrow}\rangle\}` of :math:`\sigma_z`. The spin operators are
:math:`S_i=\tfrac{\hbar}{2}\sigma_i`. A pure state corresponds to a point on the unit sphere
through its Bloch vector :math:`\mathbf s=\langle\boldsymbol\sigma\rangle`.
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.units import DIMENSIONLESS, UnitSystem

IDENTITY = np.eye(2, dtype=complex)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)

UP = np.array([1, 0], dtype=complex)
DOWN = np.array([0, 1], dtype=complex)


def _unit(n: np.ndarray | tuple[float, float, float]) -> np.ndarray:
    v = np.asarray(n, dtype=float)
    if v.shape != (3,):
        raise ValueError("a direction must have three components")
    norm = np.linalg.norm(v)
    if norm == 0:
        raise ValueError("a direction must be non-zero")
    return v / norm


def pauli_vector(n: np.ndarray | tuple[float, float, float]) -> np.ndarray:
    r""":math:`\mathbf n\cdot\boldsymbol\sigma` for the unit vector along ``n``."""
    u = _unit(n)
    return u[0] * SIGMA_X + u[1] * SIGMA_Y + u[2] * SIGMA_Z


def spin_operators(units: UnitSystem = DIMENSIONLESS) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r""":math:`(S_x,S_y,S_z)=\tfrac{\hbar}{2}(\sigma_x,\sigma_y,\sigma_z)`."""
    return tuple(0.5 * units.hbar * s for s in PAULI)  # type: ignore[return-value]


def state_from_bloch(theta: float, phi: float) -> np.ndarray:
    r""":math:`\cos\frac\theta2|{\uparrow}\rangle+e^{i\phi}\sin\frac\theta2|{\downarrow}\rangle`,
    the eigenstate of :math:`\sigma\cdot\hat n` with eigenvalue +1 for the polar angles
    :math:`(\theta,\phi)` of :math:`\hat n`."""
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)], dtype=complex)


def eigenstate(n: np.ndarray | tuple[float, float, float], sign: int = +1) -> np.ndarray:
    r"""Normalised eigenvector of :math:`\sigma\cdot\hat n` with eigenvalue ``sign`` (+1 or -1)."""
    if sign not in (+1, -1):
        raise ValueError("sign must be +1 or -1")
    u = _unit(n)
    theta = np.arccos(np.clip(u[2], -1.0, 1.0))
    phi = np.arctan2(u[1], u[0])
    if sign == +1:
        return state_from_bloch(theta, phi)
    return state_from_bloch(np.pi - theta, phi + np.pi)


def normalise(psi: np.ndarray) -> np.ndarray:
    v = np.asarray(psi, dtype=complex)
    if v.shape != (2,):
        raise ValueError("a spin-1/2 state has two components")
    norm = np.linalg.norm(v)
    if norm == 0:
        raise ValueError("the zero vector is not a state")
    return v / norm


def expectation(psi: np.ndarray, operator: np.ndarray) -> float:
    r""":math:`\langle\psi|A|\psi\rangle` for a Hermitian ``A`` (real part of the result)."""
    v = normalise(psi)
    return float(np.real(np.vdot(v, operator @ v)))


def bloch_vector(psi: np.ndarray) -> np.ndarray:
    r"""The vector :math:`\langle\boldsymbol\sigma\rangle` of a pure state.

    Its length is 1 for every normalised state."""
    v = normalise(psi)
    return np.array([np.real(np.vdot(v, s @ v)) for s in PAULI])


def spin_uncertainty(psi: np.ndarray, operator: np.ndarray) -> float:
    r""":math:`\Delta A=\sqrt{\langle A^2\rangle-\langle A\rangle^2}`."""
    m = expectation(psi, operator)
    m2 = expectation(psi, operator @ operator)
    return float(np.sqrt(max(m2 - m * m, 0.0)))


def rotation(axis: np.ndarray | tuple[float, float, float], angle: float) -> np.ndarray:
    r"""Spinor rotation :math:`U=e^{-i\alpha\,\hat n\cdot\sigma/2}`.

    Explicitly :math:`U=\cos\frac\alpha2-i\sin\frac\alpha2\,\hat n\cdot\sigma`.

    It rotates the Bloch vector by ``angle`` about ``axis`` (right-handed). A rotation by
    :math:`2\pi` gives :math:`U=-1`: the state changes sign, and only :math:`4\pi` restores it.
    """
    return np.cos(angle / 2) * IDENTITY - 1j * np.sin(angle / 2) * pauli_vector(axis)


def transition_probability(
    n_from: np.ndarray | tuple[float, float, float],
    n_to: np.ndarray | tuple[float, float, float],
) -> float:
    r"""Probability of finding spin up along ``n_to`` after preparing spin up along ``n_from``:
    :math:`|\langle n_{\rm to}|n_{\rm from}\rangle|^2=\tfrac12(1+\hat n_1\cdot\hat n_2)`, which is
    :math:`\cos^2\frac\alpha2`
    with :math:`\alpha` the angle between the two directions."""
    return float(0.5 * (1.0 + _unit(n_from) @ _unit(n_to)))


def measurement_probabilities(
    psi: np.ndarray, n: np.ndarray | tuple[float, float, float]
) -> tuple[float, float]:
    r"""(:math:`P_+`, :math:`P_-`) for a Stern-Gerlach measurement of the spin along ``n``."""
    v = normalise(psi)
    p_plus = abs(np.vdot(eigenstate(n, +1), v)) ** 2
    p_minus = abs(np.vdot(eigenstate(n, -1), v)) ** 2
    return float(p_plus), float(p_minus)


def measure(
    psi: np.ndarray,
    n: np.ndarray | tuple[float, float, float],
    rng: np.random.Generator,
) -> tuple[int, np.ndarray]:
    """Simulate one projective measurement along ``n``: returns the outcome (+1 or -1) and the
    collapsed state."""
    p_plus, _ = measurement_probabilities(psi, n)
    outcome = +1 if rng.random() < p_plus else -1
    return outcome, eigenstate(n, outcome)
