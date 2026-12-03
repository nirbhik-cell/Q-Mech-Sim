"""Plots for stationary scattering and tunnelling."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.visualization.styles import series_colors


def plot_barrier_spectrum(
    energy_over_v0: np.ndarray,
    exact: np.ndarray,
    grid_energy_over_v0: np.ndarray,
    grid_values: np.ndarray,
    theme: str = "light",
    title: str = "Square barrier: transmission against energy",
) -> Figure:
    """T(E) for a rectangular barrier: exact curve and grid-solver points, linear and log axes."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 4.0))
    for axis in (ax, bx):
        axis.plot(energy_over_v0, exact, color=colors[0], label="exact (transfer matrix)")
        axis.plot(
            grid_energy_over_v0,
            grid_values,
            "o",
            mfc="none",
            ms=6,
            color=colors[1],
            label="finite-difference scattering",
        )
        axis.axvline(1.0, color="gray", lw=0.8, ls=":")
        axis.set_xlabel(r"$E/V_0$")
    ax.set_ylabel(r"transmission $T$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title("linear scale")
    bx.set_yscale("log")
    bx.set_xlim(0, 1.0)
    bx.set_ylim(max(float(np.min(exact[exact > 0])), 1e-12) * 0.5, 1.5)
    bx.set_title(r"tunnelling regime ($E<V_0$), log scale")
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def plot_scattering_state(
    x: np.ndarray,
    potential: np.ndarray,
    psi: np.ndarray,
    energy: float,
    transmission: float,
    theme: str = "light",
) -> Figure:
    r""":math:`|\psi|^2` of a scattering state with unit incident amplitude. Left of the barrier it
    oscillates (incident plus reflected wave), inside it decays, and on the right it is flat and
    equal to :math:`T`."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.0, 3.8))
    density = np.abs(psi) ** 2
    ax.plot(x, density, color=colors[0], label=r"$|\psi|^2$")
    ax.axhline(
        transmission,
        color=colors[1],
        ls="--",
        lw=1.2,
        label=rf"$T={transmission:.3f}$ (right of barrier)",
    )
    ax.axhline(1.0, color="gray", lw=0.7, ls=":")
    inside = x[potential > 0.5 * float(np.max(potential))]
    ax.axvspan(inside[0], inside[-1], color="gray", alpha=0.2, lw=0)
    ax.text(
        0.5 * (inside[0] + inside[-1]),
        0.97 * 1.08 * float(np.max(density)),
        "barrier",
        ha="center",
        va="top",
        fontsize=9,
    )
    ax.set_xlabel("x")
    ax.set_ylabel(r"$|\psi|^2$ (incident amplitude 1)")
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(0, 1.08 * float(np.max(density)))
    ax.set_title(rf"Scattering state, $E={energy:.3g}$: interference, decay, transmission")
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    return fig


def plot_tunnelling_width(
    widths: np.ndarray, log_t: np.ndarray, kappa: float, theme: str = "light"
) -> Figure:
    r"""ln T against barrier width: a straight line of slope :math:`-2\kappa`."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(widths, log_t, "o", mfc="none", ms=7, color=colors[0], label=r"$\ln T$ (exact)")
    guide = log_t[-1] - 2 * kappa * (widths - widths[-1])
    ax.plot(widths, guide, "--", color=colors[1], label=rf"slope $-2\kappa={-2 * kappa:.3f}$")
    ax.set_xlabel("barrier width $a$")
    ax.set_ylabel(r"$\ln T$")
    ax.set_title("Tunnelling probability falls exponentially with width")
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_double_barrier(
    energies: np.ndarray,
    curves: dict[str, np.ndarray],
    level_energies: np.ndarray,
    theme: str = "light",
) -> Figure:
    """Resonant tunnelling: T(E) for several barrier thicknesses, with the finite-well levels."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    for i, (label, t) in enumerate(curves.items()):
        ax.semilogy(energies, np.maximum(t, 1e-300), color=colors[i], lw=1.4, label=label)
    for j, e in enumerate(level_energies):
        ax.axvline(
            e,
            color="gray",
            lw=0.8,
            ls=":",
            label="finite-well bound states (Lab 3)" if j == 0 else None,
        )
    ax.set_xlabel("energy $E$")
    ax.set_ylabel("transmission $T$")
    ax.set_ylim(1e-8, 2)
    ax.set_title("Double barrier: transmission peaks at the quasi-bound levels")
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    return fig


def plot_superlattice(
    energies: np.ndarray, curves: dict[int, np.ndarray], theme: str = "light"
) -> Figure:
    """T(E) for a stack of N equal barriers: minibands, each with N - 1 unit-height peaks."""
    colors = series_colors(theme)
    fig, axes = plt.subplots(len(curves), 1, figsize=(7.0, 1.7 * len(curves) + 0.8), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, (n, t) in zip(axes, curves.items(), strict=True):
        ax.plot(energies, t, color=colors[0], lw=1.0)
        ax.set_ylim(0, 1.1)
        ax.set_ylabel(rf"$N={n}$")
        ax.grid(False)
    axes[-1].set_xlabel("energy $E$")
    axes[0].set_title(r"Superlattice: minibands with $N-1$ transmission resonances each")
    fig.tight_layout()
    return fig


def plot_smooth_barrier(
    energies: np.ndarray,
    exact: np.ndarray,
    grid_energies: np.ndarray,
    grid_values: np.ndarray,
    wkb: np.ndarray,
    theme: str = "light",
) -> Figure:
    r"""Transmission through :math:`V_0/\cosh^2\alpha x`: exact formula, finite-difference points,
    and the WKB estimate."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.8, 4.0))
    ax.semilogy(energies, exact, color=colors[0], label=r"exact (Landau–Lifshitz)")
    ax.semilogy(
        grid_energies,
        grid_values,
        "o",
        mfc="none",
        ms=6,
        color=colors[1],
        label="finite difference",
    )
    ax.semilogy(energies, wkb, "--", color=colors[2], lw=1.2, label=r"WKB $e^{-2\int\kappa\,dx}$")
    ax.set_xlabel(r"energy $E$")
    ax.set_ylabel("transmission $T$")
    ax.set_title("Smooth barrier: exact, grid solver and WKB")
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    return fig


def plot_scattering_convergence(
    spacings: np.ndarray, errors: dict[str, np.ndarray], theme: str = "light"
) -> Figure:
    """|T_grid - T_exact| against the grid spacing, with an h^2 guide line."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for i, (label, err) in enumerate(errors.items()):
        ax.loglog(spacings, err, "o-", ms=5, color=colors[i], label=label)
    first = next(iter(errors.values()))
    guide = first[0] * (spacings / spacings[0]) ** 2
    ax.loglog(spacings, guide * 0.3, ":", color="gray", label=r"$\propto h^2$")
    ax.set_xlabel("grid spacing $h$")
    ax.set_ylabel(r"$|T_{\rm grid}-T_{\rm exact}|$")
    ax.set_title("Scattering on a grid: second-order convergence of T")
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    return fig
