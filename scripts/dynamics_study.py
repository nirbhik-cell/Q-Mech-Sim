"""Phase 5: time evolution, propagator comparison, figures and validation data.

Usage:  python scripts/dynamics_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/dynamics_study.json.
Dimensionless units (hbar = m = 1).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from quantum_mechanics.dynamics import (
    CrankNicolson,
    RungeKutta4,
    SpectralPropagator,
    SplitOperator,
    classical_driven_oscillator,
    coherent_state,
    evolve,
    fidelity,
    free_gaussian,
    free_gaussian_width,
    gaussian_wavepacket,
    l2_distance,
    well_revival_time,
)
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.visualization import (
    plot_conservation,
    plot_driven_oscillator,
    plot_free_spreading,
    plot_revival,
    plot_split_operator_energy,
    plot_stability,
    plot_step_cost,
    plot_temporal_convergence,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"


def fitted_order(dts: np.ndarray, errs: np.ndarray) -> float:
    ok = np.isfinite(errs) & (errs > 0)
    return float(np.polyfit(np.log(dts[ok]), np.log(errs[ok]), 1)[0])


def normalised(psi: np.ndarray, h: float) -> np.ndarray:
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * h)


def main() -> None:
    record: dict = {}

    # ------------------------------------------------------------------ free packet
    grid = Grid1D(-30.0, 30.0, 1999)
    x, h = grid.x, grid.spacing
    x0, sigma, k0 = -5.0, 1.0, 2.0
    psi0 = gaussian_wavepacket(x, x0, sigma, k0, spacing=h)
    free = SplitOperator(grid, np.zeros(grid.n_points))
    t_end, dt = 8.0, 0.01
    traj = evolve(free, psi0, t_end, dt, record_every=10, store_states=True)
    snap_times = [0.0, 2.0, 4.0, 8.0]
    snaps = []
    for t in snap_times:
        i = int(np.argmin(np.abs(traj.times - t)))
        snaps.append((t, traj.states[i], free_gaussian(x, t, x0, sigma, k0)))
    width_exact = free_gaussian_width(sigma, traj.times)
    save_both(
        lambda th: plot_free_spreading(x, snaps, traj.times, traj.std_x, width_exact, th),
        "dynamics_free_packet",
        FIGURES,
    )
    # spatial error against the continuum solution, h halving (spectral propagator: no time error)
    free_err = []
    for n in (249, 499, 999, 1999):
        g = Grid1D(-30.0, 30.0, n)
        p = gaussian_wavepacket(g.x, x0, sigma, k0, spacing=g.spacing)
        out = SpectralPropagator(g, np.zeros(n)).step(p, 0.0, 4.0)
        free_err.append(
            (g.spacing, l2_distance(out, free_gaussian(g.x, 4.0, x0, sigma, k0), g.spacing))
        )
    hs, es = np.array(free_err).T
    record["free_packet"] = {
        "width_max_relative_error": float(np.max(np.abs(traj.std_x - width_exact) / width_exact)),
        "spatial_error_h": hs.tolist(),
        "spatial_error": es.tolist(),
        "spatial_ratios": (es[:-1] / es[1:]).tolist(),
        "spatial_order": fitted_order(hs, es),
    }
    print("free packet: spatial errors", es, "ratios", es[:-1] / es[1:])

    # --------------------------------------------- temporal convergence (coherent state)
    g = Grid1D(-10.0, 10.0, 99)
    gx, gh = g.x, g.spacing
    v_ho = 0.5 * gx**2
    p_ho = normalised(coherent_state(gx, 2.0, 0.0, 1.0), gh)
    period = 2.0 * np.pi
    reference = SpectralPropagator(g, v_ho).step(p_ho, 0.0, period)
    steps = [128, 256, 512, 1024, 2048, 4096]
    dts = np.array([period / n for n in steps])
    schemes = {
        "Crank-Nicolson": CrankNicolson,
        "split operator": SplitOperator,
        "RK4": RungeKutta4,
    }
    rk4_limit = RungeKutta4(g, v_ho).max_stable_dt
    errors: dict[str, np.ndarray] = {}
    for name, cls in schemes.items():
        errs = []
        for d in dts:
            if cls is RungeKutta4 and d > 0.9 * rk4_limit:
                errs.append(np.nan)
                continue
            errs.append(l2_distance(evolve(cls(g, v_ho), p_ho, period, d).final, reference, gh))
        errors[name] = np.array(errs)
    orders = {name: fitted_order(dts, e) for name, e in errors.items()}
    save_both(
        lambda th: plot_temporal_convergence(dts, errors, orders, th),
        "dynamics_temporal_order",
        FIGURES,
    )
    record["temporal_convergence"] = {
        "dt": dts.tolist(),
        "errors": {k: v.tolist() for k, v in errors.items()},
        "orders": orders,
        "rk4_max_stable_dt": rk4_limit,
    }
    for name in errors:
        print("temporal", name, orders[name], errors[name])

    # ----------------------------------------------------- conservation over many periods
    n_periods = 20
    t_total = n_periods * period
    dt_c = period / 600.0
    tr = {}
    gc = Grid1D(-10.0, 10.0, 199)
    cx, ch = gc.x, gc.spacing
    vc = 0.5 * cx**2
    pc = normalised(coherent_state(cx, 2.0, 0.0, 1.0), ch)
    rk_c = RungeKutta4(gc, vc)
    print("RK4 limit for conservation grid", rk_c.max_stable_dt, "dt", dt_c)
    for name, prop in {
        "spectral": SpectralPropagator(gc, vc),
        "Crank-Nicolson": CrankNicolson(gc, vc),
        "split operator": SplitOperator(gc, vc),
        "RK4": rk_c,
    }.items():
        tr[name] = evolve(prop, pc, t_total, dt_c, record_every=30)
    save_both(
        lambda th: plot_conservation(
            {k: v.times for k, v in tr.items()},
            {k: np.abs(v.norms - 1.0) for k, v in tr.items()},
            {k: np.abs(v.energies - v.energies[0]) for k, v in tr.items()},
            th,
        ),
        "dynamics_conservation",
        FIGURES,
    )
    record["conservation"] = {
        "dt": dt_c,
        "t_total": t_total,
        "norm_drift": {k: v.norm_drift for k, v in tr.items()},
        "energy_drift": {k: v.energy_drift for k, v in tr.items()},
        "final_norm": {k: float(v.norms[-1]) for k, v in tr.items()},
    }
    print("conservation: norm drift", record["conservation"]["norm_drift"])
    print("conservation: energy drift", record["conservation"]["energy_drift"])

    # split-operator energy oscillation against dt
    devs, amps, split_times = {}, {}, {}
    for n in (30, 60, 120, 240):
        d = period / n
        e = evolve(SplitOperator(gc, vc), pc, 10 * period, d, record_every=max(n // 20, 1))
        devs[d] = e.energies - e.energies[0]
        split_times[d] = e.times
        amps[d] = float(np.max(np.abs(devs[d])))
    save_both(
        lambda th: plot_split_operator_energy(split_times, devs, th),
        "dynamics_split_energy",
        FIGURES,
    )
    amp_dts = np.array(list(amps))
    record["split_operator_energy"] = {
        "dt": amp_dts.tolist(),
        "amplitude": list(amps.values()),
        "slope": fitted_order(amp_dts, np.array(list(amps.values()))),
    }
    print("split-operator energy amplitude", amps, record["split_operator_energy"]["slope"])

    # ------------------------------------------------------------------------ stability
    ratios = np.array([0.25, 0.5, 0.75, 0.9, 0.99, 1.01, 1.1, 1.25, 1.5, 2.0, 4.0, 8.0])
    t_stab = 20.0
    final: dict[str, list[float]] = {k: [] for k in ("RK4", "Crank-Nicolson", "split operator")}
    rk = RungeKutta4(g, v_ho)
    for r in ratios:
        d = r * rk.max_stable_dt
        n = max(int(round(t_stab / d)), 1)
        for name, cls in schemes.items():
            val = evolve(cls(g, v_ho), p_ho, n * d, d, record_every=max(n, 1)).norms[-1]
            final[name].append(float(val) if np.isfinite(val) else 1e300)
    save_both(
        lambda th: plot_stability(ratios, {k: np.minimum(v, 1e12) for k, v in final.items()}, th),
        "dynamics_stability",
        FIGURES,
    )
    record["stability"] = {
        "dt_over_dtmax": ratios.tolist(),
        "final_norm": final,
        "dt_max": rk.max_stable_dt,
    }
    print("stability", {k: v[:8] for k, v in final.items()})

    # ------------------------------------------------------------------------ revival
    length = 1.0
    t_rev = well_revival_time(length)
    gw = Grid1D(0.0, length, 1599)
    wx, wh = gw.x, gw.spacing
    pw = gaussian_wavepacket(wx, 0.5, 0.07, 15.0, spacing=wh)
    spw = SpectralPropagator(gw, np.zeros(gw.n_points)) if gw.n_points <= 6000 else None
    ts = np.linspace(0.0, 1.0, 801) * t_rev
    states = np.array([spw.step(pw, 0.0, t) for t in ts])
    density = np.abs(states) ** 2
    fid = np.array([fidelity(pw, s, wh) for s in states])
    save_both(
        lambda th: plot_revival(wx, ts, density[::2], ts, fid, t_rev, th),
        "dynamics_revival",
        FIGURES,
    )
    half = spw.step(pw, 0.0, 0.5 * t_rev)
    mirror = -pw[::-1]
    revival_scaling = []
    for n in (99, 199, 399, 799, 1599):
        gg = Grid1D(0.0, length, n)
        pp = gaussian_wavepacket(gg.x, 0.5, 0.07, 15.0, spacing=gg.spacing)
        sp_ = SpectralPropagator(gg, np.zeros(n))
        revival_scaling.append(
            (gg.spacing, 1.0 - fidelity(pp, sp_.step(pp, 0.0, t_rev), gg.spacing))
        )
    rh, rinf = np.array(revival_scaling).T
    record["revival"] = {
        "revival_time": t_rev,
        "infidelity_at_revival_h": rh.tolist(),
        "infidelity_at_revival": rinf.tolist(),
        "infidelity_ratios": (rinf[:-1] / rinf[1:]).tolist(),
        "half_revival_mirror_l2": l2_distance(half, mirror, wh),
        "half_revival_mirror_fidelity": fidelity(mirror, half, wh),
    }
    print("revival infidelity", rinf, "ratios", rinf[:-1] / rinf[1:])
    print("half-revival mirror fidelity", fidelity(mirror, half, wh))

    # --------------------------------------------------------------- driven oscillator
    gd = Grid1D(-14.0, 14.0, 299)
    dx, dh = gd.x, gd.spacing
    f0, drive = 0.5, 1.0

    def force(t: float) -> float:
        return f0 * np.cos(drive * t)

    def v_driven(t: float) -> np.ndarray:
        return 0.5 * dx**2 - force(t) * dx

    p_d = normalised(coherent_state(dx, 0.0, 0.0, 1.0), dh)
    t_d = 12.0
    ref_dt = 0.0025
    rk_ref = RungeKutta4(gd, v_driven)
    print("driven: RK4 limit", rk_ref.max_stable_dt, "reference dt", ref_dt)
    ref = evolve(rk_ref, p_d, t_d, ref_dt, record_every=int(round(0.1 / ref_dt)))
    classical_x, _ = classical_driven_oscillator(ref.times, 1.0, force)
    dts_d = np.array([0.1, 0.05, 0.025, 0.0125])
    err_d: dict[str, list[float]] = {"Crank-Nicolson": [], "split operator": []}
    traces: dict[str, np.ndarray] = {}
    for name, cls in (("Crank-Nicolson", CrankNicolson), ("split operator", SplitOperator)):
        for d in dts_d:
            out = evolve(cls(gd, v_driven), p_d, t_d, d, record_every=max(int(round(0.1 / d)), 1))
            err_d[name].append(l2_distance(out.final, ref.final, dh))
            if d == dts_d[-1]:
                traces[name] = out.mean_x
    err_arrays = {k: np.array(v) for k, v in err_d.items()}
    orders_d = {k: fitted_order(dts_d, v) for k, v in err_arrays.items()}
    save_both(
        lambda th: plot_driven_oscillator(
            ref.times, classical_x, traces, dts_d, err_arrays, orders_d, th
        ),
        "dynamics_driven",
        FIGURES,
    )
    record["driven_oscillator"] = {
        "dt": dts_d.tolist(),
        "errors": {k: v.tolist() for k, v in err_arrays.items()},
        "orders": orders_d,
        "reference_dt": ref_dt,
        "max_x_difference_to_classical": {
            k: float(np.max(np.abs(v - classical_x))) for k, v in traces.items()
        },
        "reference_max_x_difference_to_classical": float(np.max(np.abs(ref.mean_x - classical_x))),
        "max_classical_displacement": float(np.max(np.abs(classical_x))),
    }
    # spatial error of <x>(t) against the exact classical orbit, split operator at a small step
    spatial = []
    for n in (149, 299, 599, 1199):
        gs = Grid1D(-14.0, 14.0, n)
        sx = gs.x

        def v_s(t: float, sx: np.ndarray = sx) -> np.ndarray:
            return 0.5 * sx**2 - force(t) * sx

        ps = normalised(coherent_state(sx, 0.0, 0.0, 1.0), gs.spacing)
        run = evolve(SplitOperator(gs, v_s), ps, t_d, 0.0125, record_every=8)
        xc_s, _ = classical_driven_oscillator(run.times, 1.0, force)
        spatial.append((gs.spacing, float(np.max(np.abs(run.mean_x - xc_s)))))
    sh, se = np.array(spatial).T
    record["driven_oscillator"]["spatial_h"] = sh.tolist()
    record["driven_oscillator"]["spatial_error_x"] = se.tolist()
    record["driven_oscillator"]["spatial_ratios"] = (se[:-1] / se[1:]).tolist()
    print("driven spatial error of <x>", se, se[:-1] / se[1:])
    print("driven orders", orders_d, err_arrays)
    print(
        "driven <x> vs classical",
        record["driven_oscillator"]["max_x_difference_to_classical"],
        record["driven_oscillator"]["reference_max_x_difference_to_classical"],
    )

    # ---------------------------------------------------------------------------- cost
    sizes = np.array([250, 500, 1000, 2000, 4000])
    seconds: dict[str, list[float]] = {
        k: [] for k in ("spectral", "Crank-Nicolson", "split operator", "RK4")
    }
    for n in sizes:
        gg = Grid1D(-10.0, 10.0, int(n))
        vv = 0.5 * gg.x**2
        pp = normalised(coherent_state(gg.x, 2.0, 0.0, 1.0), gg.spacing)
        for name, prop in (
            ("spectral", SpectralPropagator(gg, vv) if n <= 2000 else None),
            ("Crank-Nicolson", CrankNicolson(gg, vv)),
            ("split operator", SplitOperator(gg, vv)),
            ("RK4", RungeKutta4(gg, vv)),
        ):
            if prop is None:
                seconds[name].append(np.nan)
                continue
            prop.step(pp, 0.0, 0.01)
            reps = 200
            t0 = time.perf_counter()
            for _ in range(reps):
                prop.step(pp, 0.0, 0.01)
            seconds[name].append((time.perf_counter() - t0) / reps)
    save_both(
        lambda th: plot_step_cost(sizes, {k: np.array(v) for k, v in seconds.items()}, th),
        "dynamics_cost",
        FIGURES,
    )
    record["cost"] = {"n_points": sizes.tolist(), "seconds_per_step": seconds}
    print("cost", seconds)

    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "dynamics_study.json").write_text(json.dumps(record, indent=2))
    print("wrote figures and results/data/dynamics_study.json")


if __name__ == "__main__":
    main()
