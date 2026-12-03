"""Plots specific to the finite square well."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.numerical.eigensolvers import EigenResult
from quantum_mechanics.systems.finite_well import FiniteSquareWell
from quantum_mechanics.visualization.styles import series_colors


def plot_graphical_solution(system: FiniteSquareWell, theme: str = "light") -> Figure:
    r"""The matching conditions solved graphically.

    The circle arc :math:`\sqrt{z_0^2-z^2}` is drawn with the even branch :math:`z\tan z` and the
    odd branch :math:`-z\cot z`. Each crossing is a bound state; the number of crossings is
    :math:`\lceil 2z_0/\pi\rceil`. Branches are cut at their poles so no spurious vertical lines
    are drawn.
    """
    colors = series_colors(theme)
    z0 = system.z0
    roots = system._solve_roots()
    ymax = 1.25 * z0
    z = np.linspace(1e-6, z0, 6000)
    arc = np.sqrt(np.maximum(z0**2 - z**2, 0.0))

    def cut(y: np.ndarray) -> np.ndarray:
        y = y.copy()
        y[np.abs(y) > 3 * ymax] = np.nan
        jump = np.abs(np.diff(y, prepend=y[0])) > ymax  # a pole between neighbours
        y[jump] = np.nan
        return y

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.plot(z, arc, color="gray", lw=1.4, label=r"$\sqrt{z_0^2-z^2}$")
    ax.plot(z, cut(z * np.tan(z)), color=colors[0], label=r"even: $z\tan z$")
    ax.plot(z, cut(-z / np.tan(z)), color=colors[1], label=r"odd: $-z\cot z$")
    wr = np.sqrt(np.maximum(z0**2 - roots**2, 0.0))
    ax.plot(roots[0::2], wr[0::2], "o", color=colors[0], ms=7, mfc="none", mew=1.6)
    ax.plot(roots[1::2], wr[1::2], "o", color=colors[1], ms=7, mfc="none", mew=1.6)
    for k in range(int(z0 // (np.pi / 2)) + 1):
        ax.axvline(k * np.pi / 2, color="gray", lw=0.6, ls=":")
    ax.set_xlim(0, z0 * 1.02)
    ax.set_ylim(0, ymax)
    ax.set_xlabel(r"$z = ka$")
    ax.set_ylabel(r"$\kappa a$")
    ax.set_title(rf"Graphical solution, $z_0={z0:.1f}$: {len(roots)} bound states")
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    return fig


def plot_levels_vs_depth(
    z0_values: np.ndarray, energies_over_depth: list[np.ndarray], theme: str = "light"
) -> Figure:
    r"""Bound-state energies :math:`E_n/V_0` against :math:`z_0`.

    ``energies_over_depth[i]`` holds the levels that exist at ``z0_values[i]``. A new level enters
    from :math:`E=0` each time :math:`z_0` passes a multiple of :math:`\pi/2`; in the deep limit
    every level sinks toward the infinite-well values :math:`-1 + (n\pi/2z_0)^2`.
    """
    colors = series_colors(theme)
    n_max = max(len(e) for e in energies_over_depth)
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for n in range(n_max):
        pts = [(z, e[n]) for z, e in zip(z0_values, energies_over_depth, strict=True) if len(e) > n]
        zs, es = zip(*pts, strict=True)
        ax.plot(zs, es, color=colors[n % len(colors)], lw=1.5)
    for k in range(1, int(z0_values[-1] // (np.pi / 2)) + 1):
        ax.axvline(k * np.pi / 2, color="gray", lw=0.6, ls=":")
    ax.axhline(0.0, color="gray", lw=0.9)
    ax.set_xlim(z0_values[0], z0_values[-1])
    ax.set_ylim(-1.0, 0.02)
    ax.set_xlabel(r"$z_0=\frac{a}{\hbar}\sqrt{2mV_0}$")
    ax.set_ylabel(r"$E_n/V_0$")
    ax.set_title(r"Bound levels appear at $z_0 = (n-1)\pi/2$ and sink as the well deepens")
    fig.tight_layout()
    return fig


def plot_penetration(
    system: FiniteSquareWell,
    result: EigenResult,
    levels: tuple[int, ...] = (1, 3, 5),
    theme: str = "light",
) -> Figure:
    r"""Left: :math:`|\psi|^2` on a log axis, numerical points against the exact curve, so the
    exponential tail :math:`e^{-2\kappa|x|}` is a straight line. Right: probability outside the well
    for every bound state."""
    colors = series_colors(theme)
    a = system.half_width
    x = result.grid.x
    stride = max(len(x) // 400, 1)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    for i, n in enumerate(levels):
        exact = system.analytic_wavefunction(n, x) ** 2
        ax.semilogy(x / a, exact, color=colors[i], label=rf"exact $n={n}$")
        ax.semilogy(
            x[::stride] / a,
            result.states[::stride, n - 1] ** 2,
            ".",
            ms=3,
            color=colors[i],
            alpha=0.7,
        )
    ax.axvspan(-1, 1, color="gray", alpha=0.12, lw=0)
    ax.set_ylim(1e-12, 3.0)
    ax.set_xlim(-3.5, 3.5)
    ax.set_xlabel(r"$x/a$")
    ax.set_ylabel(r"$|\psi_n|^2$")
    ax.set_title("Exponential tails (dots: numerical)")
    ax.legend(loc="upper right", fontsize=9)
    ns = np.arange(1, system.n_bound + 1)
    bx.bar(ns, [system.probability_outside(int(n)) for n in ns], color=colors[0], width=0.6)
    bx.set_xlabel("quantum number $n$")
    bx.set_ylabel("probability outside the well")
    bx.set_title("Forbidden-region probability")
    bx.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    fig.tight_layout()
    return fig


def plot_infinite_limit(z0_values: np.ndarray, ratios: np.ndarray, theme: str = "light") -> Figure:
    r"""Ground-state energy above the well floor divided by the infinite-well value, against
    :math:`z_0`, with the leading asymptote :math:`1-2/z_0` (the box looks :math:`1/\kappa` wider
    on each side)."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(z0_values, ratios, "o", mfc="none", ms=6, color=colors[0], label="exact finite well")
    zz = np.linspace(z0_values.min(), z0_values.max(), 300)
    ax.plot(zz, 1 - 2 / zz, "--", color=colors[1], label=r"$1-2/z_0$")
    ax.axhline(1.0, color="gray", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xlabel(r"$z_0$")
    ax.set_ylabel(r"$(E_1+V_0)\,/\,E_1^{\infty}$")
    ax.set_title("Deep-well limit: the finite well approaches the infinite well")
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_alignment_effect(
    n_arbitrary: np.ndarray,
    coeff_arbitrary: np.ndarray,
    n_aligned: np.ndarray,
    coeff_aligned: np.ndarray,
    theme: str = "light",
) -> Figure:
    r"""Ground-state error divided by :math:`h^2`: roughly constant when the well edge sits on the
    same place in a grid cell at every refinement, wandering when it does not. Both are
    :math:`O(h^2)`; only the coefficient changes."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.semilogx(n_arbitrary, coeff_arbitrary, "o-", ms=5, color=colors[1], label="arbitrary $N$")
    ax.semilogx(n_aligned, coeff_aligned, "s-", ms=5, color=colors[0], label="edge on a grid point")
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("interior points $N$")
    ax.set_ylabel(r"$(E_1-E_1^{\rm exact})/|E_1^{\rm exact}|\,/\,(h/a)^2$")
    ax.set_title("Second-order error, alignment-dependent coefficient")
    ax.legend(loc="best")
    fig.tight_layout()
    return fig
