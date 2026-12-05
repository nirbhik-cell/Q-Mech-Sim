r"""Quantum channels in the Kraus representation: :math:`\rho\to\sum_kK_k\rho K_k^\dagger`.

A channel is completely positive and trace preserving (CPTP) when it has a Kraus form with
:math:`\sum_kK_k^\dagger K_k=\mathbb 1`.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from quantum_mechanics.spin.operators import IDENTITY, PAULI, SIGMA_Z


@dataclass(frozen=True)
class Channel:
    """A channel given by its Kraus operators."""

    kraus: tuple[np.ndarray, ...]
    name: str = "channel"

    def __post_init__(self) -> None:
        shapes = {np.asarray(k).shape for k in self.kraus}
        if len(shapes) != 1 or len(next(iter(shapes))) != 2:
            raise ValueError("Kraus operators must be matrices of one common shape")

    @property
    def input_dim(self) -> int:
        return int(np.asarray(self.kraus[0]).shape[1])

    def completeness_defect(self) -> float:
        r"""Largest entry of :math:`\sum_kK_k^\dagger K_k-\mathbb 1`.

        It is 0 for a trace-preserving map."""
        total = sum(np.asarray(k).conj().T @ np.asarray(k) for k in self.kraus)
        return float(np.max(np.abs(total - np.eye(self.input_dim))))

    def is_trace_preserving(self, atol: float = 1e-12) -> bool:
        return self.completeness_defect() <= atol

    def apply(self, rho: np.ndarray) -> np.ndarray:
        """Image of ``rho`` under the channel."""
        r = np.asarray(rho, dtype=complex)
        return sum(np.asarray(k) @ r @ np.asarray(k).conj().T for k in self.kraus)

    def choi(self) -> np.ndarray:
        r"""Choi matrix :math:`\sum_{ij}|i\rangle\langle j|\otimes\Phi(|i\rangle\langle j|)`.

        The map is completely positive exactly when this matrix is positive semidefinite."""
        d = self.input_dim
        out = 0
        for i in range(d):
            for j in range(d):
                e = np.zeros((d, d), dtype=complex)
                e[i, j] = 1.0
                out = out + np.kron(e, self.apply(e))
        return out

    def compose(self, other: Channel) -> Channel:
        """The channel 'first ``other``, then ``self``'."""
        ks = tuple(a @ b for a in self.kraus for b in other.kraus)
        return Channel(ks, f"{self.name} after {other.name}")

    def acting_on(self, index: int, dims: Sequence[int]) -> Channel:
        """Extend to act on subsystem ``index`` of a composite system with local dimensions
        ``dims``."""
        d = [int(x) for x in dims]
        if not 0 <= index < len(d) or d[index] != self.input_dim:
            raise ValueError("index/dims do not match the channel's dimension")
        ks = []
        for k in self.kraus:
            factors = [np.eye(x, dtype=complex) for x in d]
            factors[index] = np.asarray(k, dtype=complex)
            out = np.array([[1.0 + 0j]])
            for f in factors:
                out = np.kron(out, f)
            ks.append(out)
        return Channel(tuple(ks), f"{self.name} on subsystem {index}")


def _check_probability(p: float, name: str) -> float:
    if not 0.0 <= p <= 1.0:
        raise ValueError(f"{name} must lie in [0, 1]")
    return float(p)


def identity_channel(dim: int = 2) -> Channel:
    return Channel((np.eye(dim, dtype=complex),), "identity")


def dephasing(p: float) -> Channel:
    r"""Phase flip with probability ``p``: :math:`\rho\to(1-p)\rho+p\,\sigma_z\rho\sigma_z`.

    The off-diagonal elements shrink by :math:`1-2p`; populations are untouched."""
    p = _check_probability(p, "p")
    return Channel((np.sqrt(1 - p) * IDENTITY, np.sqrt(p) * SIGMA_Z), "dephasing")


def bit_flip(p: float) -> Channel:
    r""":math:`\rho\to(1-p)\rho+p\,\sigma_x\rho\sigma_x`."""
    p = _check_probability(p, "p")
    return Channel((np.sqrt(1 - p) * IDENTITY, np.sqrt(p) * PAULI[0]), "bit flip")


def depolarizing(p: float) -> Channel:
    r""":math:`\rho\to(1-p)\rho+p\,\mathbb 1/2`: the Bloch vector shrinks by :math:`1-p`.

    Kraus operators :math:`\sqrt{1-3p/4}\,\mathbb 1` and :math:`\sqrt{p/4}\,\sigma_i`."""
    p = _check_probability(p, "p")
    ks = (np.sqrt(1 - 0.75 * p) * IDENTITY, *(np.sqrt(p / 4) * s for s in PAULI))
    return Channel(ks, "depolarizing")


def amplitude_damping(gamma: float) -> Channel:
    r"""Decay of spin up (index 0) to spin down (index 1) with probability ``gamma``.

    :math:`K_0=\operatorname{diag}(\sqrt{1-\gamma},1)`, :math:`K_1=\sqrt\gamma\,\sigma_-`, with
    :math:`\sigma_-=|{\downarrow}\rangle\langle{\uparrow}|`. For a decay rate :math:`\Gamma`,
    :math:`\gamma=1-e^{-\Gamma t}`."""
    g = _check_probability(gamma, "gamma")
    k0 = np.array([[np.sqrt(1 - g), 0], [0, 1]], dtype=complex)
    k1 = np.array([[0, 0], [np.sqrt(g), 0]], dtype=complex)
    return Channel((k0, k1), "amplitude damping")


def bloch_map(channel: Channel) -> tuple[np.ndarray, np.ndarray]:
    r"""The affine action :math:`\mathbf r\to M\mathbf r+\mathbf c` of a qubit channel on the Bloch
    ball.

    It is found from the images of the maximally mixed state and of the three Pauli-axis states, so
    it needs no assumption about the Kraus form."""
    if channel.input_dim != 2:
        raise ValueError("Bloch maps are defined for qubit channels")
    half = 0.5 * IDENTITY
    c = np.array([np.real(np.trace(channel.apply(half) @ s)) for s in PAULI])
    m = np.empty((3, 3))
    for j, s_in in enumerate(PAULI):
        out = channel.apply(0.5 * (IDENTITY + s_in))
        m[:, j] = [np.real(np.trace(out @ s)) for s in PAULI] - c
    return m, c
