"""Wavefunction plots."""

from __future__ import annotations

from collections.abc import Callable

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.numerical.eigensolvers import EigenResult
from quantum_mechanics.visualization.styles import series_colors


def plot_eigenfunctions(
    result: EigenResult,
    analytic: Callable[[int, np.ndarray], np.ndarray] | None = None,
    theme: str = "light",
    xlabel: str = "x / L",
    x_scale: float = 1.0,
    psi_scale: float = 1.0,
    title: str = "Energy eigenfunctions",
    first_index: int = 1,
    xlim: tuple[float, float] | None = None,
) -> Figure:
    """One panel per eigenfunction (walls added back), optionally against the exact one.

    ``analytic(n, x)`` returns the exact eigenfunction with quantum number ``n``; the lowest
    level has ``n = first_index`` (1 for the box, 0 for the oscillator). The exact function is
    sign-aligned with the numerical one, since eigenvectors are only defined up to a sign.
    ``x_scale`` and ``psi_scale`` divide the plotted x and psi, so axes can be shown in
    units of L and 1/sqrt(L). ``xlim`` is in the scaled x units.
    """
    colors = series_colors(theme)
    xw = result.grid.x_with_walls
    full = result.grid.pad_with_walls(result.states)
    k = result.n_states
    fig, axes = plt.subplots(k, 1, figsize=(6.4, 1.3 * k + 0.8), sharex=True)
    axes = np.atleast_1d(axes)
    for i, ax in enumerate(axes):
        n = first_index + i
        ax.plot(xw / x_scale, full[:, i] / psi_scale, color=colors[0], label="numerical")
        if analytic is not None:
            exact = analytic(n, xw)
            sign = 1.0 if np.dot(full[:, i], exact) >= 0 else -1.0
            ax.plot(
                xw / x_scale,
                sign * exact / psi_scale,
                "--",
                color=colors[1],
                lw=1.1,
                label="exact",
            )
        ax.axhline(0, color="gray", lw=0.6)
        ax.set_ylabel(rf"$\psi_{{{n}}}$")
        ax.grid(False)
        if i == 0 and analytic is not None:
            ax.legend(loc="lower center", ncols=2, fontsize=9)
    if xlim is not None:
        axes[-1].set_xlim(*xlim)
    axes[-1].set_xlabel(xlabel)
    axes[0].set_title(title)
    fig.tight_layout()
    return fig
