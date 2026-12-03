"""Plots for time evolution and propagator comparison."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import NullFormatter

from quantum_mechanics.visualization.styles import THEMES, series_colors


def _style_for(names: list[str], theme: str) -> dict[str, dict]:
    """Stable colour and marker per scheme, so every figure uses the same identity."""
    colors = series_colors(theme)
    markers = ["o", "s", "^", "D", "v"]
    return {
        n: {"color": colors[i % len(colors)], "marker": markers[i % 5]} for i, n in enumerate(names)
    }


def _plain_log_ticks(*axes) -> None:
    """Drop the crowded minor tick labels that matplotlib adds on short log axes."""
    for axis in axes:
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.yaxis.set_minor_formatter(NullFormatter())


def plot_free_spreading(
    x: np.ndarray,
    snapshots: list[tuple[float, np.ndarray, np.ndarray]],
    times: np.ndarray,
    width_numeric: np.ndarray,
    width_exact: np.ndarray,
    theme: str = "light",
    title: str = "Free Gaussian packet (dimensionless units)",
) -> Figure:
    r"""Left: :math:`|\psi|^2` at several times, numerical (dots) over exact (lines). Right: the
    width :math:`\Delta x(t)` against :math:`\sigma_0\sqrt{1+(\hbar t/2m\sigma_0^2)^2}`."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    for i, (t, num, exact) in enumerate(snapshots):
        c = colors[i % len(colors)]
        ax.plot(x, np.abs(exact) ** 2, color=c, lw=1.4, label=rf"$t={t:g}$")
        ax.plot(x[::18], np.abs(num[::18]) ** 2, "o", ms=3.2, color=c)
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$|\psi(x,t)|^2$")
    ax.legend(fontsize=9, title="lines: exact, dots: numerical", title_fontsize=8)
    bx.plot(times, width_exact, color=colors[0], label="exact")
    bx.plot(
        times[::3], width_numeric[::3], "o", mfc="none", ms=5, color=colors[1], label="numerical"
    )
    bx.set_xlabel("$t$")
    bx.set_ylabel(r"width $\Delta x$")
    bx.legend(fontsize=9)
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def plot_temporal_convergence(
    dts: np.ndarray,
    errors: dict[str, np.ndarray],
    orders: dict[str, float],
    theme: str = "light",
    title: str = "Time-step error relative to the spectral solution",
) -> Figure:
    r"""Log-log :math:`L^2` error against :math:`\Delta t` for each scheme with fitted slopes, and
    :math:`\Delta t^2`, :math:`\Delta t^4` guides."""
    style = _style_for(list(errors), theme)
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for name, err in errors.items():
        ok = np.isfinite(err)
        ax.loglog(
            dts[ok],
            err[ok],
            marker=style[name]["marker"],
            ms=5,
            color=style[name]["color"],
            label=f"{name}  (slope {orders[name]:.2f})",
        )
    d = np.asarray(dts, dtype=float)
    first = errors[next(iter(errors))]
    ax.loglog(
        d, 0.3 * first[0] * (d / d[0]) ** 2, ":", color="gray", lw=1.0, label=r"$\propto\Delta t^2$"
    )
    ax.loglog(
        d,
        3e-3 * first[0] * (d / d[0]) ** 4,
        "--",
        color="gray",
        lw=1.0,
        label=r"$\propto\Delta t^4$",
    )
    _plain_log_ticks(ax)
    ax.set_xlabel(r"time step $\Delta t$")
    ax.set_ylabel(r"$\|\psi_{\Delta t}-\psi_{\rm exact}\|_{L^2}$")
    ax.set_title(title)
    ax.legend(fontsize=9, loc="lower right")
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig


def plot_conservation(
    times: dict[str, np.ndarray],
    norm_deviation: dict[str, np.ndarray],
    energy_deviation: dict[str, np.ndarray],
    theme: str = "light",
    title: str = "Conserved quantities over many periods (same time step for all schemes)",
) -> Figure:
    r"""Left: :math:`|\,\|\psi\|^2-1|`. Right: :math:`|\langle H\rangle-E_0|`, both on log axes."""
    style = _style_for(list(times), theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 4.0), sharex=True)
    floor = 1e-17
    for name in times:
        for axis, data in ((ax, norm_deviation[name]), (bx, energy_deviation[name])):
            axis.semilogy(
                times[name], np.maximum(data, floor), color=style[name]["color"], label=name, lw=1.5
            )
    ax.set_ylabel(r"$|\sum|\psi|^2h-1|$")
    bx.set_ylabel(r"$|\langle H\rangle-\langle H\rangle_0|$")
    for axis in (ax, bx):
        axis.set_xlabel("$t$")
        axis.set_ylim(1e-17, 1e2)
    ax.legend(fontsize=9, loc="center right")
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def plot_split_operator_energy(
    times: dict[float, np.ndarray],
    deviations: dict[float, np.ndarray],
    theme: str = "light",
) -> Figure:
    r"""Split-operator energy error against time for several steps ``dt`` (keys): bounded, with
    amplitude :math:`\propto\Delta t^2` and no drift (left), and the amplitude against
    :math:`\Delta t` (right)."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 3.8), gridspec_kw={"width_ratios": [1.5, 1]})
    for i, (dt, dev) in enumerate(deviations.items()):
        ax.plot(
            times[dt], dev, color=colors[i % len(colors)], lw=1.2, label=rf"$\Delta t={dt:.3f}$"
        )
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\langle H\rangle-\langle H\rangle_0$")
    ax.set_ylim(top=0.45 * abs(min(np.min(d) for d in deviations.values())))
    ax.legend(fontsize=8, ncol=4, loc="upper center")
    dts = np.array(list(deviations))
    amps = np.array([np.max(np.abs(d)) for d in deviations.values()])
    bx.loglog(dts, amps, "o-", color=colors[0], label="max deviation")
    bx.loglog(dts, amps[0] * (dts / dts[0]) ** 2, ":", color="gray", label=r"$\propto\Delta t^2$")
    bx.set_xlabel(r"$\Delta t$")
    bx.set_ylabel("oscillation amplitude")
    bx.legend(fontsize=9)
    bx.grid(True, which="both", alpha=0.5)
    _plain_log_ticks(bx)
    fig.suptitle("Split-operator energy error")
    fig.tight_layout()
    return fig


def plot_stability(
    ratios: np.ndarray,
    final_norms: dict[str, np.ndarray],
    theme: str = "light",
    title: str = "Norm after a fixed time against time step",
) -> Figure:
    r"""Final norm against :math:`\Delta t/\Delta t_{\max}`.

    :math:`\Delta t_{\max}=2\sqrt2\hbar/E_{\max}` is the RK4 limit. Unitary schemes stay at 1 for
    any step; RK4 explodes just beyond the limit."""
    style = _style_for(list(final_norms), theme)
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for name, vals in final_norms.items():
        ax.semilogy(
            ratios, vals, marker=style[name]["marker"], ms=5, color=style[name]["color"], label=name
        )
    ax.set_xscale("log")
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8], labels=["0.25", "0.5", "1", "2", "4", "8"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.axvline(1.0, color="gray", ls=":", lw=1.0)
    ax.text(1.02, 3e-3, r"$\Delta t=\Delta t_{\max}$", fontsize=9, color=THEMES[theme]["dim"])
    ax.set_xlabel(r"$\Delta t/\Delta t_{\max}$")
    ax.set_ylabel(r"$\sum|\psi|^2h$ at final time")
    ax.set_ylim(1e-2, 1e14)
    ax.set_title(title)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout()
    return fig


def plot_revival(
    x: np.ndarray,
    times: np.ndarray,
    density: np.ndarray,
    fidelity_times: np.ndarray,
    fidelity_values: np.ndarray,
    revival_time: float,
    theme: str = "light",
) -> Figure:
    r"""Quantum carpet of a packet in the infinite well (left) and its overlap with the start
    (right). At :math:`T_{\rm rev}=4mL^2/\pi\hbar` the packet returns to its start; at half that
    time it is the mirror image."""
    colors = series_colors(theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.2), gridspec_kw={"width_ratios": [1.1, 1]})
    cmap = "magma" if theme == "dark" else "viridis"
    im = ax.imshow(
        density,
        origin="lower",
        aspect="auto",
        cmap=cmap,
        extent=(x[0], x[-1], times[0] / revival_time, times[-1] / revival_time),
        vmax=np.percentile(density, 99.7),
    )
    ax.set_xlabel("$x/L$")
    ax.set_ylabel(r"$t/T_{\rm rev}$")
    ax.set_title(r"$|\psi(x,t)|^2$")
    ax.grid(False)
    fig.colorbar(im, ax=ax, pad=0.02)
    bx.plot(fidelity_times / revival_time, fidelity_values, color=colors[0])
    bx.axvline(0.5, color="gray", ls=":", lw=0.9)
    bx.axvline(1.0, color="gray", ls=":", lw=0.9)
    bx.set_xlabel(r"$t/T_{\rm rev}$")
    bx.set_ylabel(r"$|\langle\psi_0|\psi(t)\rangle|^2$")
    bx.set_title("return probability")
    bx.set_ylim(0, 1.05)
    fig.suptitle("Wavepacket revival in the infinite well")
    fig.tight_layout()
    return fig


def plot_driven_oscillator(
    times: np.ndarray,
    classical: np.ndarray,
    numeric: dict[str, np.ndarray],
    dts: np.ndarray,
    errors: dict[str, np.ndarray],
    orders: dict[str, float],
    theme: str = "light",
) -> Figure:
    r"""Resonantly driven oscillator, :math:`V=\tfrac12m\omega^2x^2-F_0\cos(\Omega t)x`, started in
    the ground state. Ehrenfest's theorem is exact here, so :math:`\langle x\rangle(t)` equals the
    classical orbit (left); the second-order scheme error against the finest run (right)."""
    style = _style_for(list(numeric), theme)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 4.0))
    ax.plot(times, classical, color="gray", lw=2.4, alpha=0.6, label="classical orbit")
    for name, vals in numeric.items():
        ax.plot(
            times[::4],
            vals[::4],
            marker=style[name]["marker"],
            ls="none",
            ms=4,
            mfc="none",
            color=style[name]["color"],
            label=name,
        )
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\langle x\rangle$")
    ax.legend(fontsize=9)
    for name, err in errors.items():
        bx.loglog(
            dts,
            err,
            marker=style[name]["marker"],
            ms=5,
            color=style[name]["color"],
            label=f"{name}  (slope {orders[name]:.2f})",
        )
    first = next(iter(errors.values()))
    bx.loglog(
        dts, first[-1] * (dts / dts[-1]) ** 2, ":", color="gray", label=r"$\propto\Delta t^2$"
    )
    bx.set_xlabel(r"$\Delta t$")
    bx.set_xticks(dts, labels=[f"{d:g}" for d in dts])
    bx.set_ylabel(r"$\|\psi-\psi_{\rm ref}\|_{L^2}$")
    bx.legend(fontsize=9)
    bx.grid(True, which="both", alpha=0.5)
    _plain_log_ticks(bx)
    fig.suptitle("Time-dependent Hamiltonian: driven harmonic oscillator")
    fig.tight_layout()
    return fig


def plot_step_cost(
    n_points: np.ndarray,
    seconds: dict[str, np.ndarray],
    theme: str = "light",
) -> Figure:
    """Wall-clock time per step against grid size for each scheme."""
    style = _style_for(list(seconds), theme)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for name, vals in seconds.items():
        ok = np.isfinite(vals)
        ax.loglog(
            n_points[ok],
            vals[ok],
            marker=style[name]["marker"],
            ms=5,
            color=style[name]["color"],
            label=name,
        )
    ax.set_xlabel("grid points $N$")
    ax.set_ylabel("time per step (s)")
    ax.set_title("Cost of one time step")
    _plain_log_ticks(ax)
    ax.legend(fontsize=9)
    ax.grid(True, which="both", alpha=0.5)
    fig.tight_layout()
    return fig
