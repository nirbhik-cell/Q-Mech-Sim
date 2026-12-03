"""Probability-density plots."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.numerical.eigensolvers import EigenResult
from quantum_mechanics.visualization.styles import series_colors


def plot_probability_densities(
    result: EigenResult,
    theme: str = "light",
    xlabel: str = "x / L",
    x_scale: float = 1.0,
    density_scale: float = 1.0,
    density_label: str = r"$|\psi_n|^2\,L$",
    title: str = "Probability densities",
) -> Figure:
    """Overlay |psi_n|^2 for every computed state, each filled under its curve."""
    colors = series_colors(theme)
    xw = result.grid.x_with_walls
    full = result.grid.pad_with_walls(result.states)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    for n in range(1, result.n_states + 1):
        rho = np.abs(full[:, n - 1]) ** 2 / density_scale
        c = colors[(n - 1) % len(colors)]
        ax.plot(xw / x_scale, rho, color=c, label=rf"$n={n}$")
        ax.fill_between(xw / x_scale, rho, alpha=0.12, color=c)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(density_label)
    ax.set_title(title)
    ax.legend(ncols=result.n_states, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    return fig
