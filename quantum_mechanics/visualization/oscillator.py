"""Plots specific to the harmonic oscillator: quantum versus classical densities."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.numerical.eigensolvers import EigenResult
from quantum_mechanics.systems.harmonic_oscillator import HarmonicOscillator
from quantum_mechanics.visualization.styles import series_colors


def plot_quantum_vs_classical(
    system: HarmonicOscillator,
    result: EigenResult,
    levels: tuple[int, ...] = (0, 1, 5, 20),
    theme: str = "light",
) -> Figure:
    """One panel per level: |psi_n|^2 (filled) against the classical density (dashed).

    Lengths are in units of the oscillator length, densities in 1/l. The shaded background marks
    the classically forbidden region |x| > A_n, which the quantum density enters.
    """
    colors = series_colors(theme)
    ell = system.oscillator_length
    x = result.grid.x
    fig, axes = plt.subplots(len(levels), 1, figsize=(6.4, 1.9 * len(levels) + 0.6), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, n in zip(axes, levels, strict=True):
        amp = system.turning_point(n)
        rho = result.states[:, n] ** 2 * ell
        classical = np.minimum(system.classical_density(n, x) * ell, 1.5 * rho.max())
        ax.axvspan(-x[-1] / ell, -amp / ell, color="gray", alpha=0.15, lw=0)
        ax.axvspan(amp / ell, x[-1] / ell, color="gray", alpha=0.15, lw=0)
        ax.fill_between(x / ell, rho, color=colors[0], alpha=0.35, lw=0)
        ax.plot(x / ell, rho, color=colors[0], label="quantum")
        ax.plot(x / ell, classical, "--", color=colors[1], lw=1.2, label="classical")
        ax.set_ylabel(rf"$n={n}$")
        ax.set_ylim(0, 1.5 * rho.max())
        ax.grid(False)
        if n == levels[0]:
            ax.legend(loc="upper right", fontsize=9, ncols=2)
    axes[-1].set_xlim(
        -1.35 * system.turning_point(levels[-1]) / ell,
        1.35 * system.turning_point(levels[-1]) / ell,
    )
    axes[-1].set_xlabel(r"$x/\ell$")
    axes[0].set_title(r"Quantum $|\psi_n|^2\ell$ and classical density (shaded: forbidden)")
    fig.tight_layout()
    return fig


def plot_uncertainty_ladder(
    n_values: np.ndarray, products_over_minimum: np.ndarray, theme: str = "light"
) -> Figure:
    r"""Delta x Delta p in units of hbar/2 against n, with the exact line 2n+1."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(n_values, 2 * n_values + 1, "-", color=colors[1], label=r"exact $2n+1$")
    ax.plot(
        n_values,
        products_over_minimum,
        "o",
        mfc="none",
        ms=7,
        color=colors[0],
        label="numerical",
    )
    ax.axhline(1.0, color="gray", lw=0.8, ls=":")
    ax.text(n_values[-1], 1.0, r"  Heisenberg bound", va="bottom", ha="right", fontsize=9)
    ax.set_xlabel("quantum number $n$")
    ax.set_ylabel(r"$\Delta x\,\Delta p\,/\,(\hbar/2)$")
    ax.set_title("Oscillator uncertainty product: minimal only for the ground state")
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig
