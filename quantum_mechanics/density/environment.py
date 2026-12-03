r"""Decoherence from entanglement with an environment: the central-spin dephasing model.

A system qubit couples to :math:`N` environment spins through :math:`H=\tfrac\hbar2\sigma_z^S
\otimes\sum_kg_k\sigma_z^k`. The environment starts in :math:`|+\rangle^{\otimes N}`. The joint
state
stays pure, but the system's reduced state is mixed, and its coherence is

.. math:: \rho_{01}(t)=\rho_{01}(0)\prod_{k=1}^N\cos(g_kt).

Each environment spin acts as a 'which-state' detector of the system; the product of cosines is
the overlap of the two environment states that go with system up and system down.
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.density.matrices import density_matrix, partial_trace
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def decoherence_factor(couplings: np.ndarray, t: float) -> float:
    r""":math:`\prod_k\cos(g_kt)`, the factor multiplying the system's coherence."""
    return float(np.prod(np.cos(np.asarray(couplings, dtype=float) * t)))


def joint_state(
    system_state: np.ndarray,
    couplings: np.ndarray,
    t: float,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    r"""State vector of system plus environment after time ``t``, from an explicit
    :math:`2^{N+1}`-dimensional evolution (the Hamiltonian is diagonal in the z basis)."""
    g = np.asarray(couplings, dtype=float)
    n = g.size
    plus = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
    env = np.array([1.0 + 0j])
    for _ in range(n):
        env = np.kron(env, plus)
    psi = np.kron(np.asarray(system_state, dtype=complex).ravel(), env)
    # energies: (hbar/2) * s_sys * sum_k g_k s_k with s = +-1 for each spin
    signs = np.array([1.0, -1.0])
    energy = np.array([0.0])
    for gk in g:
        energy = (energy[:, None] + gk * signs[None, :]).ravel()
    diag = 0.5 * units.hbar * (signs[:, None] * energy[None, :]).ravel()
    return np.exp(-1j * diag * t / units.hbar) * psi


def reduced_system_state(
    system_state: np.ndarray,
    couplings: np.ndarray,
    t: float,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    """Density matrix of the system alone: the environment is traced out of the joint pure state."""
    n = np.asarray(couplings).size
    psi = joint_state(system_state, couplings, t, units)
    return partial_trace(density_matrix(psi), [2] * (n + 1), keep=[0])
