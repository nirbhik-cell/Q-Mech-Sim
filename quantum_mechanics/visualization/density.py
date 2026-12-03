"""Plots for density matrices, channels and decoherence."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from quantum_mechanics.visualization.styles import THEMES, series_colors


def plot_channel_images(
    panels: list[tuple[str, np.ndarray, np.ndarray]], theme: str = "light"
) -> Figure:
    r"""Image of the :math:`x`-:math:`z` great circle of the Bloch sphere under qubit channels.

    Each panel is (title, M, c) of the affine map :math:`\mathbf r\to M\mathbf r+\mathbf c`."""
    colors = series_colors(theme)
    a = np.linspace(0, 2 * np.pi, 200)
    circle = np.vstack([np.sin(a), np.zeros_like(a), np.cos(a)])
    fig, axes = plt.subplots(1, len(panels), figsize=(3.0 * len(panels), 3.4), sharey=True)
    for ax, (title, m, c) in zip(np.atleast_1d(axes), panels, strict=True):
        image = m @ circle + c[:, None]
        ax.plot(circle[0], circle[2], color=THEMES[theme]["dim"], lw=1.0, ls=":")
        ax.plot(image[0], image[2], color=colors[0])
        ax.fill(image[0], image[2], color=colors[0], alpha=0.15)
        ax.plot([c[0]], [c[2]], "+", color=colors[1], ms=9)
        ax.set_aspect("equal")
        ax.set_xlim(-1.1, 1.1)
        ax.set_ylim(-1.1, 1.1)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(r"$r_x$")
    np.atleast_1d(axes)[0].set_ylabel(r"$r_z$")
    fig.suptitle(
        r"Channels shrink and shift the Bloch ball ($x$-$z$ section; "
        r"$+$ marks the image of $\mathbb{1}/2$)",
        fontsize=11,
    )
    fig.tight_layout()
    return fig


def plot_relaxation(
    times: np.ndarray,
    lindblad: np.ndarray,
    bloch: np.ndarray,
    purity: np.ndarray,
    entropy: np.ndarray,
    theme: str = "light",
) -> Figure:
    """Bloch components from the master equation (lines) and the Bloch equations (markers), with
    purity and entropy of the state."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.0), gridspec_kw={"width_ratios": [1.6, 1]})
    for k, name in enumerate("xyz"):
        ax.plot(times, lindblad[:, k], color=colors[k], label=rf"$s_{name}$")
        ax.plot(times[::10], bloch[::10, k], "o", ms=3.5, mfc="none", color=colors[k])
    ax.set_xlabel("$t$")
    ax.set_ylabel("Bloch vector")
    ax.set_ylim(-1.05, 1.35)
    ax.legend(ncol=3, loc="upper center", fontsize=9)
    ax.set_title("lines: Lindblad, markers: Bloch equations")
    bx.plot(times, purity, color=colors[3], label=r"purity $\mathrm{Tr}\,\rho^2$")
    bx.plot(times, entropy / np.log(2), color=colors[4], label="entropy (bits)")
    bx.set_xlabel("$t$")
    bx.set_ylim(0, 1.35)
    bx.legend(loc="upper center", fontsize=9)
    fig.suptitle("Precession with relaxation and dephasing")
    fig.tight_layout()
    return fig


def plot_damped_rabi(
    times: np.ndarray,
    curves: list[tuple[str, np.ndarray, np.ndarray]],
    theme: str = "light",
) -> Figure:
    r"""Driven, damped qubit: :math:`\langle\sigma_z\rangle` (lines: master equation, markers: the
    closed form :math:`e^{-t/T}\cos\omega_1t` for :math:`T_1=T_2=T`)."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    for i, (label, numeric, exact) in enumerate(curves):
        ax.plot(times, numeric, color=colors[i], label=label)
        ax.plot(times[::12], exact[::12], "o", ms=3.4, mfc="none", color=colors[i])
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\langle\sigma_z\rangle$")
    ax.set_ylim(-1.1, 1.5)
    ax.legend(ncol=3, loc="upper center", fontsize=9)
    ax.set_title("Damped Rabi oscillations at infinite temperature")
    fig.tight_layout()
    return fig


def plot_entanglement_decay(
    rate_times: np.ndarray,
    curves: list[tuple[str, np.ndarray, np.ndarray]],
    theme: str = "light",
) -> Figure:
    r"""Concurrence of two qubits under independent local noise against :math:`\Gamma t`; lines are
    closed forms, markers the numerical Wootters concurrence."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    for i, (label, numeric, exact) in enumerate(curves):
        # a later curve that repeats an earlier one is dashed so both stay visible
        repeats = any(np.allclose(exact, other[2]) for other in curves[:i])
        ax.plot(rate_times, exact, color=colors[i], ls=(0, (5, 5)) if repeats else "-", label=label)
        ax.plot(rate_times[::6], numeric[::6], "o", ms=4, mfc="none", color=colors[i])
    ax.set_xlabel(r"$\Gamma t$")
    ax.set_ylabel("concurrence")
    ax.set_ylim(-0.03, 1.45)
    ax.legend(fontsize=9, loc="upper right")
    ax.set_title("Decay of entanglement; one state loses it at a finite time")
    fig.tight_layout()
    return fig


def plot_central_spin(
    times: np.ndarray,
    series: list[tuple[int, np.ndarray, np.ndarray]],
    envelope: np.ndarray,
    theme: str = "light",
) -> Figure:
    r"""Coherence :math:`|\rho_{01}(t)/\rho_{01}(0)|` of a qubit coupled to ``N`` spins (lines: the
    product formula, markers: partial trace of the full state) and the short-time Gaussian
    :math:`e^{-t^2\sum g_k^2/2}` for the largest ``N``."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    for i, (n, formula, full) in enumerate(series):
        ax.plot(times, np.abs(formula), color=colors[i], label=rf"$N={n}$")
        ax.plot(times[::15], np.abs(full[::15]), "o", ms=3.6, mfc="none", color=colors[i])
    ax.plot(times, envelope, ":", color=THEMES[theme]["text"], label="Gaussian, largest $N$")
    ax.set_xlabel("$t$")
    ax.set_ylabel("coherence")
    ax.set_ylim(-0.03, 1.4)
    ax.legend(ncol=3, loc="upper center", fontsize=9)
    ax.set_title("Decoherence from tracing out a spin environment")
    fig.tight_layout()
    return fig
