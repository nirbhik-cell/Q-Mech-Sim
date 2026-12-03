"""Convergence and cost plots."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.numerical.convergence import ConvergenceStudy
from quantum_mechanics.visualization.styles import series_colors


def plot_error_vs_spacing(
    study: ConvergenceStudy,
    theme: str = "light",
    spacing_scale: float = 1.0,
    first_index: int = 1,
    spacing_label: str = r"grid spacing $h / L$",
    title: str = "Second-order convergence of the finite-difference eigenvalues",
) -> Figure:
    """Log-log relative error vs grid spacing, with an h^2 reference line.

    ``first_index`` is the quantum number of the lowest level (1 for the box, 0 for the oscillator).
    """
    colors = series_colors(theme)
    h = study.spacings / spacing_scale
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for k in range(study.errors.shape[1]):
        ax.loglog(
            h,
            study.errors[:, k],
            "o-",
            ms=4,
            color=colors[k % len(colors)],
            label=rf"$n={k + first_index}$  (slope {study.orders[k]:.2f})",
        )
    ref = study.errors[0, 0] * (h / h[0]) ** 2
    ax.loglog(h, ref * 0.3, ":", color="gray", label=r"$\propto h^2$ reference")
    ax.set_xlabel(spacing_label)
    ax.set_ylabel(r"relative energy error $|E_n-E_n^{\mathrm{exact}}|/E_n^{\mathrm{exact}}$")
    ax.set_title(title)
    ax.legend(fontsize=9)
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig


def plot_cost(study: ConvergenceStudy, theme: str = "light") -> Figure:
    """Wall-clock time of the sparse solve against the number of grid points."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.loglog(study.n_points, study.solve_seconds, "o-", color=colors[0])
    ax.set_xlabel("interior grid points $N$")
    ax.set_ylabel("solve time (s)")
    ax.set_title(f"Cost of the {study.method} eigensolve")
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig


def plot_spectrum_error_profile(
    n_levels: np.ndarray, rel_errors: np.ndarray, h_over_l: float, theme: str = "light"
) -> Figure:
    """Error vs level index at fixed grid, with the predicted (n pi h/L)^2/12 curve."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.loglog(n_levels, rel_errors, "o", color=colors[0], label="numerical")
    ax.loglog(
        n_levels,
        (n_levels * np.pi * h_over_l) ** 2 / 12.0,
        "--",
        color=colors[1],
        label=r"$(n\pi h/L)^2/12$",
    )
    ax.set_xlabel("quantum number $n$")
    ax.set_ylabel("relative energy error")
    ax.set_title("Error grows as $n^2$: high levels need finer grids")
    ax.legend()
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig
