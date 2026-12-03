"""Driving a propagator over many steps and recording conserved quantities."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from quantum_mechanics.dynamics.propagators import Propagator
from quantum_mechanics.numerical.grids import Grid1D


@dataclass(frozen=True)
class Trajectory:
    """Recorded history of an evolution.

    ``norms`` is :math:`\\sum|\\psi|^2h`, ``energies`` is :math:`\\langle H(t)\\rangle`, and
    ``states`` holds the wavefunction at every recorded time when requested (otherwise ``None``).
    ``final`` is always the state at ``t_final``.
    """

    grid: Grid1D
    times: np.ndarray
    norms: np.ndarray
    energies: np.ndarray
    mean_x: np.ndarray
    std_x: np.ndarray
    final: np.ndarray
    states: np.ndarray | None

    @property
    def norm_drift(self) -> float:
        """Largest |norm - initial norm| over the recorded times."""
        return float(np.max(np.abs(self.norms - self.norms[0])))

    @property
    def energy_drift(self) -> float:
        """Largest |E - E(0)| over the recorded times (meaningful for a static potential)."""
        return float(np.max(np.abs(self.energies - self.energies[0])))


def evolve(
    propagator: Propagator,
    psi0: np.ndarray,
    t_final: float,
    dt: float,
    record_every: int = 1,
    store_states: bool = False,
) -> Trajectory:
    """Step ``psi0`` from t = 0 to ``t_final`` with a fixed ``dt``.

    ``t_final / dt`` must be an integer (to 1e-9) so that every scheme is compared at the same
    final time. Diagnostics are recorded every ``record_every`` steps, and always at the end.
    """
    if dt <= 0 or t_final <= 0:
        raise ValueError("dt and t_final must be positive")
    n_steps = int(round(t_final / dt))
    if n_steps < 1 or abs(n_steps * dt - t_final) > 1e-9 * max(t_final, 1.0):
        raise ValueError("t_final must be an integer multiple of dt")
    if record_every < 1:
        raise ValueError("record_every must be at least 1")

    grid = propagator.grid
    x, h = grid.x, grid.spacing
    psi = np.asarray(psi0, dtype=complex)
    if psi.shape != (grid.n_points,):
        raise ValueError("psi0 must have one value per interior grid point")

    times, norms, energies, means, stds, states = [], [], [], [], [], []

    def record(step: int) -> None:
        t = step * dt
        dens = np.abs(psi) ** 2 * h
        mean = np.sum(dens * x)
        second = np.sum(dens * x**2)
        times.append(t)
        norms.append(float(np.sum(dens)))
        energies.append(propagator.energy(psi, t))
        means.append(float(mean))
        stds.append(float(np.sqrt(np.maximum(second - mean**2, 0.0))))
        if store_states:
            states.append(psi.copy())

    record(0)
    with np.errstate(all="ignore"):
        for k in range(n_steps):
            psi = propagator.step(psi, k * dt, dt)
            if (k + 1) % record_every == 0 or k + 1 == n_steps:
                record(k + 1)

    return Trajectory(
        grid=grid,
        times=np.array(times),
        norms=np.array(norms),
        energies=np.array(energies),
        mean_x=np.array(means),
        std_x=np.array(stds),
        final=psi,
        states=np.array(states) if store_states else None,
    )


def fidelity(phi: np.ndarray, psi: np.ndarray, spacing: float) -> float:
    r""":math:`|\langle\phi|\psi\rangle|^2` (insensitive to a global phase)."""
    return float(abs(np.vdot(phi, psi) * spacing) ** 2)


def l2_distance(a: np.ndarray, b: np.ndarray, spacing: float) -> float:
    r""":math:`\big(\sum|a-b|^2h\big)^{1/2}`, the discrete :math:`L^2` distance."""
    return float(np.sqrt(np.sum(np.abs(a - b) ** 2) * spacing))
