r"""Density matrices: validity, mixtures, purity, entropy, distances, partial trace, entanglement.

Entropies use the natural logarithm unless ``base`` is given (``base=2`` for bits).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from quantum_mechanics.spin.operators import IDENTITY, PAULI, SIGMA_Y


def density_matrix(psi: np.ndarray) -> np.ndarray:
    r""":math:`|\psi\rangle\langle\psi|` for a state vector (normalised here)."""
    v = np.asarray(psi, dtype=complex).ravel()
    norm = np.linalg.norm(v)
    if norm == 0:
        raise ValueError("the zero vector is not a state")
    v = v / norm
    return np.outer(v, v.conj())


def mixture(probabilities: Sequence[float], states: Sequence[np.ndarray]) -> np.ndarray:
    r""":math:`\rho=\sum_ip_i|\psi_i\rangle\langle\psi_i|` (or of density matrices
    ``states[i]``)."""
    p = np.asarray(probabilities, dtype=float)
    if p.ndim != 1 or p.size != len(states):
        raise ValueError("one probability per state is required")
    if np.any(p < 0) or not np.isclose(p.sum(), 1.0, atol=1e-12):
        raise ValueError("probabilities must be non-negative and sum to 1")
    out = 0
    for weight, s in zip(p, states, strict=True):
        arr = np.asarray(s, dtype=complex)
        out = out + weight * (arr if arr.ndim == 2 else density_matrix(arr))
    return out


def maximally_mixed(dim: int) -> np.ndarray:
    r""":math:`\mathbb 1/d`."""
    if dim < 1:
        raise ValueError("dim must be at least 1")
    return np.eye(dim, dtype=complex) / dim


def validity_defects(rho: np.ndarray) -> tuple[float, float, float]:
    """(Hermiticity defect, |trace - 1|, most negative eigenvalue magnitude) of ``rho``."""
    r = np.asarray(rho, dtype=complex)
    if r.ndim != 2 or r.shape[0] != r.shape[1]:
        raise ValueError("a density matrix is square")
    herm = float(np.max(np.abs(r - r.conj().T)))
    trace = float(abs(np.trace(r) - 1.0))
    evals = np.linalg.eigvalsh(0.5 * (r + r.conj().T))
    return herm, trace, float(max(-evals.min(), 0.0))


def is_density_matrix(rho: np.ndarray, atol: float = 1e-10) -> bool:
    """Hermitian, unit trace and positive semidefinite, to ``atol``."""
    return all(d <= atol for d in validity_defects(rho))


def purity(rho: np.ndarray) -> float:
    r""":math:`\operatorname{Tr}\rho^2`: 1 for a pure state, :math:`1/d` for the maximally mixed
    one."""
    r = np.asarray(rho, dtype=complex)
    return float(np.real(np.trace(r @ r)))


def von_neumann_entropy(rho: np.ndarray, base: float | None = None) -> float:
    r""":math:`S=-\operatorname{Tr}\rho\ln\rho` from the eigenvalues, with :math:`0\ln0=0`."""
    evals = np.linalg.eigvalsh(0.5 * (np.asarray(rho) + np.asarray(rho).conj().T))
    evals = evals[evals > 1e-15]
    s = max(0.0, float(-np.sum(evals * np.log(evals))))  # no -0.0 from rounding
    return s if base is None else s / float(np.log(base))


def _sqrtm_psd(a: np.ndarray) -> np.ndarray:
    w, v = np.linalg.eigh(0.5 * (a + a.conj().T))
    return (v * np.sqrt(np.clip(w, 0.0, None))) @ v.conj().T


def fidelity(rho: np.ndarray, sigma: np.ndarray) -> float:
    r"""Uhlmann fidelity :math:`F=\big(\operatorname{Tr}\sqrt{\sqrt\rho\,\sigma\sqrt\rho}\big)^2`.

    It equals :math:`\langle\psi|\sigma|\psi\rangle` if :math:`\rho` is the pure state :math:`\psi`.
    """
    root = _sqrtm_psd(np.asarray(rho, dtype=complex))
    inner = _sqrtm_psd(root @ np.asarray(sigma, dtype=complex) @ root)
    return float(np.real(np.trace(inner)) ** 2)


def trace_distance(rho: np.ndarray, sigma: np.ndarray) -> float:
    r""":math:`\tfrac12\operatorname{Tr}|\rho-\sigma|`: 0 for equal states, 1 for orthogonal pure
    ones."""
    diff = np.asarray(rho, dtype=complex) - np.asarray(sigma, dtype=complex)
    return float(0.5 * np.sum(np.abs(np.linalg.eigvalsh(0.5 * (diff + diff.conj().T)))))


def expectation(rho: np.ndarray, operator: np.ndarray) -> float:
    r""":math:`\langle A\rangle=\operatorname{Tr}(\rho A)` (real part)."""
    return float(np.real(np.trace(np.asarray(rho) @ np.asarray(operator))))


def bloch_vector_from_rho(rho: np.ndarray) -> np.ndarray:
    r""":math:`r_i=\operatorname{Tr}(\rho\sigma_i)` of a single-qubit density matrix."""
    r = np.asarray(rho, dtype=complex)
    if r.shape != (2, 2):
        raise ValueError("a qubit density matrix is 2x2")
    return np.array([expectation(r, s) for s in PAULI])


def rho_from_bloch(r: np.ndarray | Sequence[float]) -> np.ndarray:
    r""":math:`\rho=\tfrac12(\mathbb 1+\mathbf r\cdot\boldsymbol\sigma)`; needs :math:`|\mathbf
    r|\le1`."""
    v = np.asarray(r, dtype=float)
    if v.shape != (3,):
        raise ValueError("a Bloch vector has three components")
    if np.linalg.norm(v) > 1.0 + 1e-12:
        raise ValueError("|r| must not exceed 1")
    return 0.5 * (IDENTITY + v[0] * PAULI[0] + v[1] * PAULI[1] + v[2] * PAULI[2])


def tensor(*factors: np.ndarray) -> np.ndarray:
    """Kronecker product of the arguments, left to right."""
    out = np.array([[1.0 + 0j]])
    for f in factors:
        out = np.kron(out, np.asarray(f, dtype=complex))
    return out


def partial_trace(rho: np.ndarray, dims: Sequence[int], keep: Sequence[int]) -> np.ndarray:
    r"""Reduced density matrix on the subsystems ``keep`` (indices into ``dims``).

    ``rho`` acts on :math:`\bigotimes_k\mathbb C^{d_k}` with ``dims = [d_0, d_1, ...]``.
    """
    d = [int(x) for x in dims]
    r = np.asarray(rho, dtype=complex)
    if r.shape != (int(np.prod(d)),) * 2:
        raise ValueError("rho does not match dims")
    keep = sorted(set(int(k) for k in keep))
    if not keep or keep[0] < 0 or keep[-1] >= len(d):
        raise ValueError("keep must list valid subsystem indices")
    n = len(d)
    traced = [k for k in range(n) if k not in keep]
    t = r.reshape(d + d)
    # trace out one subsystem at a time, from the highest index down
    for count, k in enumerate(sorted(traced, reverse=True)):
        n_now = n - count
        t = np.trace(t, axis1=k, axis2=k + n_now)
    dim_keep = int(np.prod([d[k] for k in keep]))
    return t.reshape(dim_keep, dim_keep)


def bell_state(index: int = 0) -> np.ndarray:
    r"""Bell states as vectors in :math:`\mathbb C^2\otimes\mathbb C^2`:
    0: :math:`(|00\rangle+|11\rangle)/\sqrt2`, 1: :math:`(|00\rangle-|11\rangle)/\sqrt2`,
    2: :math:`(|01\rangle+|10\rangle)/\sqrt2`, 3: :math:`(|01\rangle-|10\rangle)/\sqrt2`."""
    s = 1.0 / np.sqrt(2.0)
    table = {
        0: [s, 0, 0, s],
        1: [s, 0, 0, -s],
        2: [0, s, s, 0],
        3: [0, s, -s, 0],
    }
    if index not in table:
        raise ValueError("index must be 0, 1, 2 or 3")
    return np.array(table[index], dtype=complex)


def concurrence(rho: np.ndarray) -> float:
    r"""Wootters concurrence of a two-qubit state: 0 for separable states, 1 for Bell states.

    :math:`C=\max(0,\lambda_1-\lambda_2-\lambda_3-\lambda_4)` with :math:`\lambda_i` the square
    roots,
    in decreasing order, of the eigenvalues of :math:`\rho\,(\sigma_y\otimes\sigma_y)\rho^*
    (\sigma_y\otimes\sigma_y)`.
    """
    r = np.asarray(rho, dtype=complex)
    if r.shape != (4, 4):
        raise ValueError("concurrence is defined for two qubits")
    yy = np.kron(SIGMA_Y, SIGMA_Y)
    rho_tilde = yy @ r.conj() @ yy
    lam = np.sqrt(np.clip(np.sort(np.real(np.linalg.eigvals(r @ rho_tilde)))[::-1], 0.0, None))
    return float(max(0.0, lam[0] - lam[1] - lam[2] - lam[3]))


def entanglement_entropy(psi: np.ndarray, dims: Sequence[int], keep: Sequence[int]) -> float:
    """Von Neumann entropy of the reduced state of a pure state on the subsystems ``keep``."""
    rho = density_matrix(psi)
    return von_neumann_entropy(partial_trace(rho, dims, keep))
