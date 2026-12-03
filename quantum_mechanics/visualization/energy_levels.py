"""Energy-level diagrams and numerical-vs-analytic energy comparisons."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.visualization.styles import series_colors


def plot_energy_levels(
    x: np.ndarray,
    potential: np.ndarray,
    energies: np.ndarray,
    states: np.ndarray,
    theme: str = "light",
    xlabel: str = "x / L",
    energy_label: str = r"energy $E / E_1$",
    x_scale: float = 1.0,
    energy_scale: float = 1.0,
    wavefunction_height: float | None = None,
    title: str = "Potential and energy levels",
    first_index: int = 1,
    xlim: tuple[float, float] | None = None,
    ylim: tuple[float, float] | None = None,
) -> Figure:
    """Levels as horizontal lines, each with its wavefunction drawn on top as a baseline offset.

    ``x`` and ``states`` (columns = states) must include the boundary points when walls are drawn.
    ``first_index`` is the quantum number of the lowest level. ``xlim`` and ``ylim`` are in the
    scaled units.
    """
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.plot(x / x_scale, potential / energy_scale, color="gray", lw=1.2, label="potential")
    if wavefunction_height is None:
        gaps = np.diff(energies / energy_scale)
        wavefunction_height = 0.45 * float(np.min(gaps)) if gaps.size else 0.5
    peak = np.max(np.abs(states))
    for i, e in enumerate(energies / energy_scale):
        n = first_index + i
        c = colors[i % len(colors)]
        ax.axhline(e, color=c, lw=0.8, alpha=0.6)
        ax.plot(x / x_scale, e + wavefunction_height * states[:, i] / peak, color=c)
        ax.text(
            xlim[1] if xlim is not None else x[-1] / x_scale,
            e,
            rf"  $n={n}$",
            va="center",
            ha="left",
            color=c,
            fontsize=9,
        )
    ax.set_xlabel(xlabel)
    ax.set_ylabel(energy_label)
    ax.set_title(title)
    ax.set_xlim(*(xlim if xlim is not None else (x[0] / x_scale, x[-1] / x_scale)))
    if ylim is not None:
        ax.set_ylim(*ylim)
    fig.tight_layout()
    return fig


def plot_energy_comparison(
    n_values: np.ndarray,
    numerical: np.ndarray,
    exact: np.ndarray,
    theme: str = "light",
    energy_unit_label: str = r"$E_1$",
    energy_scale: float = 1.0,
    exact_label: str = r"exact $n^2E_1$",
) -> Figure:
    """Numerical vs exact energies against n (top) and the relative difference (bottom)."""
    colors = series_colors(theme)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.4, 5.0), sharex=True, height_ratios=[2, 1])
    ax1.plot(n_values, exact / energy_scale, "-", color=colors[1], label=exact_label)
    ax1.plot(
        n_values,
        numerical / energy_scale,
        "o",
        color=colors[0],
        ms=6,
        mfc="none",
        label="numerical",
    )
    ax1.set_ylabel(rf"energy $/$ {energy_unit_label}")
    ax1.set_title("Numerical versus analytical energy levels")
    ax1.legend()
    rel = np.abs(numerical - exact) / np.abs(exact)
    ax2.semilogy(n_values, rel, "s-", color=colors[2], ms=5)
    ax2.set_ylabel(r"$|E_n - E_n^{\mathrm{exact}}|/E_n^{\mathrm{exact}}$")
    ax2.set_xlabel("quantum number $n$")
    ax2.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    fig.tight_layout()
    return fig
