"""Plots for spin-1/2 systems."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import NullFormatter

from quantum_mechanics.visualization.styles import THEMES, series_colors


def _draw_sphere(ax, theme: str) -> None:
    """Wireframe unit sphere with labelled axes."""
    t = THEMES[theme]
    u = np.linspace(0, 2 * np.pi, 49)
    v = np.linspace(0, np.pi, 25)
    for vv in np.linspace(0.0, np.pi, 7)[1:-1]:
        ax.plot(
            np.cos(u) * np.sin(vv),
            np.sin(u) * np.sin(vv),
            np.cos(vv) * np.ones_like(u),
            color=t["grid"],
            lw=0.6,
        )
    for uu in np.linspace(0, np.pi, 7)[:-1]:
        for sgn in (1, -1):
            ax.plot(
                sgn * np.cos(uu) * np.sin(v),
                sgn * np.sin(uu) * np.sin(v),
                np.cos(v),
                color=t["grid"],
                lw=0.6,
            )
    for vec, label in (((1.35, 0, 0), "$x$"), ((0, 1.35, 0), "$y$"), ((0, 0, 1.35), "$z$")):
        ax.plot([0, vec[0]], [0, vec[1]], [0, vec[2]], color=t["dim"], lw=1.0)
        ax.text(vec[0] * 1.08, vec[1] * 1.08, vec[2] * 1.08, label, color=t["text"], ha="center")
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    # off-centre limits move the sphere down, evening out the margins above and below
    ax.set_zlim(-0.8, 1.2)
    ax.set_box_aspect((1, 1, 1), zoom=1.2)
    ax.set_axis_off()


def plot_bloch_trajectories(
    trajectories: list[tuple[str, np.ndarray]],
    theme: str = "light",
    title: str = "Bloch-sphere trajectories",
    view: tuple[float, float] = (22.0, -55.0),
) -> Figure:
    """Paths of the Bloch vector on the unit sphere. Each entry is (label, array of shape (n, 3));
    the start is marked with a dot and the end with a cross."""
    colors = series_colors(theme)
    fig = plt.figure(figsize=(5.6, 5.4))
    ax = fig.add_subplot(111, projection="3d")
    _draw_sphere(ax, theme)
    for i, (label, path) in enumerate(trajectories):
        c = colors[i % len(colors)]
        ax.plot(path[:, 0], path[:, 1], path[:, 2], color=c, lw=1.8, label=label)
        ax.scatter(*path[0], color=c, s=28, marker="o")
        ax.scatter(*path[-1], color=c, s=36, marker="x")
    ax.view_init(*view)
    # sphere outline: in orthographic projection, the great circle facing the viewer
    ax.set_proj_type("ortho")
    elev, azim = np.radians(view)
    right = np.array([-np.sin(azim), np.cos(azim), 0.0])
    up = np.array([-np.sin(elev) * np.cos(azim), -np.sin(elev) * np.sin(azim), np.cos(elev)])
    phi = np.linspace(0, 2 * np.pi, 181)
    rim = np.outer(np.cos(phi), right) + np.outer(np.sin(phi), up)
    ax.plot(*rim.T, color=THEMES[theme]["dim"], lw=0.8)
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title(title)
    fig.tight_layout()
    return fig


def plot_larmor(
    times: np.ndarray,
    numeric: np.ndarray,
    exact: np.ndarray,
    omega: float,
    theme: str = "light",
) -> Figure:
    r"""Components of :math:`\langle\boldsymbol\sigma\rangle` during Larmor precession: numerical
    (markers) over the exact rotation (lines), and the deviation underneath."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(
        2, 1, figsize=(7.0, 5.0), sharex=True, gridspec_kw={"height_ratios": [2.4, 1]}
    )
    for k, name in enumerate(("x", "y", "z")):
        ax.plot(times, exact[:, k], color=colors[k], label=rf"$\langle\sigma_{name}\rangle$")
        ax.plot(times[::12], numeric[::12, k], "o", ms=3.4, mfc="none", color=colors[k])
    ax.set_ylabel("Bloch vector")
    ax.set_ylim(-1.0, 1.45)
    ax.legend(ncol=3, fontsize=9, loc="upper center")
    ax.set_title(rf"Larmor precession at $|\omega|={omega:g}$: lines exact, markers numerical")
    dev = np.max(np.abs(numeric - exact), axis=1)
    bx.semilogy(times, np.maximum(dev, 1e-17), color=colors[3])
    bx.set_ylabel("max deviation")
    bx.set_xlabel("$t$")
    fig.tight_layout()
    return fig


def plot_rabi(
    times: np.ndarray,
    curves: list[tuple[str, np.ndarray, np.ndarray]],
    theme: str = "light",
) -> Figure:
    r"""Spin-flip probability against time for several detunings. Each entry is
    (label, numerical :math:`P_\downarrow`, exact :math:`P_\downarrow`)."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for i, (label, num, ex) in enumerate(curves):
        c = colors[i % len(colors)]
        ax.plot(times, ex, color=c, label=label)
        ax.plot(times[::25], num[::25], "o", ms=3.2, mfc="none", color=c)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$P_\downarrow(t)$")
    ax.set_ylim(-0.02, 1.4)
    ax.legend(
        fontsize=9,
        title="lines: exact, markers: numerical",
        title_fontsize=8,
        loc="upper center",
        ncol=2,
    )
    ax.set_title("Rabi oscillations in a rotating field")
    fig.tight_layout()
    return fig


def plot_rabi_lineshape(
    detuning: np.ndarray,
    exact: np.ndarray,
    numeric_detuning: np.ndarray,
    numeric: np.ndarray,
    coupling: float,
    theme: str = "light",
) -> Figure:
    r"""Flip probability after a pulse of length :math:`\pi/\omega_1`, against detuning:
    the resonance line :math:`\omega_1^2/(\Delta^2+\omega_1^2)\sin^2(\pi\Omega/2\omega_1)`."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    ax.plot(detuning / coupling, exact, color=colors[0], label="exact")
    ax.plot(
        numeric_detuning / coupling,
        numeric,
        "o",
        mfc="none",
        ms=5,
        color=colors[1],
        label="numerical (Magnus, fourth order)",
    )
    ax.set_xlabel(r"detuning $\Delta/\omega_1$")
    ax.set_ylabel(r"$P_\downarrow$ after a $\pi$ pulse")
    ax.legend(fontsize=9)
    ax.set_title("Rabi resonance")
    fig.tight_layout()
    return fig


def plot_spin_convergence(
    steps: np.ndarray,
    errors: dict[str, np.ndarray],
    orders: dict[str, float],
    theme: str = "light",
) -> Figure:
    """State error against number of steps for the two integrators, with fitted orders."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    h = 1.0 / np.asarray(steps, dtype=float)
    for i, (name, err) in enumerate(errors.items()):
        ax.loglog(
            h,
            err,
            marker="os"[i % 2],
            ms=5,
            color=colors[i],
            label=f"{name}  (slope {orders[name]:.2f})",
        )
    first = next(iter(errors.values()))
    ax.loglog(h, 0.5 * first[0] * (h / h[0]) ** 2, ":", color="gray", label=r"$\propto h^2$")
    ax.loglog(h, 0.5 * first[0] * (h / h[0]) ** 4, "--", color="gray", label=r"$\propto h^4$")
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"step size $h/T$")
    ax.set_ylabel(r"$\max|\psi_h-\psi_{\rm exact}|$")
    ax.set_title("Time-dependent spin Hamiltonian: order of the integrators")
    ax.legend(fontsize=9, loc="lower right")
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig


def plot_spinor_rotation(
    angles: np.ndarray, amplitudes: np.ndarray, probability: np.ndarray, theme: str = "light"
) -> Figure:
    r"""Rotation about z of the state :math:`(|{\uparrow}\rangle+|{\downarrow}\rangle)/\sqrt2` by an
    angle :math:`\alpha` from 0 to :math:`4\pi`. The component :math:`\langle{\uparrow}|\psi\rangle`
    is :math:`e^{-i\alpha/2}/\sqrt2`: its sign flips at :math:`2\pi` (the Bloch vector is back at
    its start), and only :math:`4\pi` restores the spinor."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 3.8))
    ax.plot(
        angles / np.pi,
        np.real(amplitudes),
        color=colors[0],
        label=r"Re $\sqrt{2}\langle\uparrow|\psi\rangle$",
    )
    ax.plot(
        angles / np.pi,
        np.imag(amplitudes),
        color=colors[1],
        label=r"Im $\sqrt{2}\langle\uparrow|\psi\rangle$",
    )
    for x in (2.0, 4.0):
        ax.axvline(x, color="gray", ls=":", lw=0.9)
    ax.set_xlabel(r"rotation angle $\alpha/\pi$")
    ax.set_ylabel("amplitude")
    ax.set_ylim(-1.1, 1.6)
    ax.legend(fontsize=9, loc="upper center", ncol=2)
    ax.set_title("spinor: back to itself only after $4\\pi$")
    bx.plot(angles / np.pi, probability, color=colors[2])
    bx.set_xlabel(r"rotation angle $\alpha/\pi$")
    bx.set_ylabel(r"$|\langle\psi_0|\psi(\alpha)\rangle|^2$")
    bx.set_ylim(-0.02, 1.05)
    bx.set_title("overlap with the initial state")
    fig.tight_layout()
    return fig


def plot_stern_gerlach(
    angles: np.ndarray,
    exact: np.ndarray,
    sample_angles: np.ndarray,
    frequency: np.ndarray,
    error: np.ndarray,
    shots: int,
    theme: str = "light",
) -> Figure:
    r"""Probability of 'spin up' along a direction at angle :math:`\alpha` to the preparation axis:
    :math:`\cos^2(\alpha/2)` (line) and simulated frequencies with binomial error bars."""
    colors = series_colors(theme)
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    ax.plot(angles / np.pi, exact, color=colors[0], label=r"$\cos^2(\alpha/2)$")
    ax.errorbar(
        sample_angles / np.pi,
        frequency,
        yerr=error,
        fmt="o",
        ms=4,
        capsize=2,
        color=colors[1],
        label=f"simulated, {shots} shots each",
    )
    ax.set_xlabel(r"angle between preparation and measurement axes, $\alpha/\pi$")
    ax.set_ylabel(r"$P(+)$")
    ax.legend(fontsize=9)
    ax.set_title("Stern-Gerlach: repeated measurement of a prepared spin")
    fig.tight_layout()
    return fig
