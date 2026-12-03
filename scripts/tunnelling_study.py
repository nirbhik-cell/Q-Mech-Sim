"""Stationary scattering and tunnelling figures, studies and validation data.

Usage:  python scripts/tunnelling_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.scattering import (
    LayeredPotential,
    double_barrier,
    poschl_teller_transmission,
    rectangular_barrier,
    rectangular_barrier_transmission,
    scatter_on_grid,
    superlattice,
    transmission,
    wkb_transmission,
)
from quantum_mechanics.systems import FiniteSquareWell
from quantum_mechanics.visualization import (
    plot_barrier_spectrum,
    plot_double_barrier,
    plot_scattering_convergence,
    plot_scattering_state,
    plot_smooth_barrier,
    plot_superlattice,
    plot_tunnelling_width,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

V0, A = 2.0, 1.0  # square barrier, hbar = m = 1


def fwhm(energies: np.ndarray, t: np.ndarray) -> float:
    above = energies[t >= t.max() / 2.0]
    return float(above.max() - above.min())


def barrier_spectrum(record):
    barrier = LayeredPotential((A,), (V0,), x0=2.0)
    m = 100
    grid = Grid1D(0.0, 5.0, 5 * m - 1)
    v_grid = barrier.averaged_on(grid)
    e_dense = np.linspace(0.02, 3.0, 600) * V0
    t_exact = transmission(e_dense, barrier)
    e_pts = np.linspace(0.05, 3.0, 24) * V0
    t_pts = np.array([scatter_on_grid(grid, v_grid, float(e)).transmission for e in e_pts])
    t_ref = transmission(e_pts, barrier)
    save_both(
        lambda t: plot_barrier_spectrum(e_dense / V0, t_exact, e_pts / V0, t_pts, t),
        "tunnelling_spectrum",
        FIGURES,
    )
    record["square_spectrum"] = {
        "h": grid.spacing,
        "max_abs_error_vs_transfer_matrix": float(np.max(np.abs(t_pts - t_ref))),
        "max_abs_diff_transfer_matrix_vs_closed_form": float(
            np.max(np.abs(t_exact - rectangular_barrier_transmission(e_dense, V0, A)))
        ),
    }
    return barrier


def scattering_state(record):
    e_state = 0.98
    big = LayeredPotential((A,), (V0,), x0=6.0)
    grid2 = Grid1D(0.0, 12.0, 12 * 100 - 1)
    v2 = big.averaged_on(grid2)
    out = scatter_on_grid(grid2, v2, e_state)
    save_both(
        lambda t: plot_scattering_state(
            grid2.x, v2, out.wavefunction, e_state, out.transmission, t
        ),
        "tunnelling_state",
        FIGURES,
    )
    t_exact_state = float(transmission(e_state, big)[0])
    record["scattering_state"] = {
        "energy": e_state,
        "T_grid": out.transmission,
        "T_exact": t_exact_state,
        "R_plus_T_minus_1": out.transmission + out.reflection - 1.0,
        "max_density_left": float(np.max(np.abs(out.wavefunction[:500]) ** 2)),
        "min_density_left": float(np.min(np.abs(out.wavefunction[:500]) ** 2)),
    }


def width_dependence(record):
    v_b, e_b = 5.0, 1.0
    kappa = float(np.sqrt(2 * (v_b - e_b)))
    widths = np.linspace(0.5, 3.5, 13)
    log_t = np.log([transmission(e_b, rectangular_barrier(v_b, w))[0] for w in widths])
    save_both(lambda t: plot_tunnelling_width(widths, log_t, kappa, t), "tunnelling_width", FIGURES)
    slope = float(np.polyfit(widths[widths >= 2.0], log_t[widths >= 2.0], 1)[0])
    record["width_dependence"] = {"slope": slope, "minus_two_kappa": -2 * kappa}
    return kappa, slope


def double_barrier_resonances(record):
    fw = FiniteSquareWell(half_width=1.0, depth=50.0)
    levels = fw.analytic_energies(6) + 50.0
    thick = (0.3, 0.4, 0.5)
    curves = {}
    resonance_record = {}
    for b in thick:
        stack = double_barrier(50.0, b, 2.0)
        clusters = [np.linspace(e0 * 0.99, e0 * 1.01, 40001) for e0 in levels]
        energies = np.unique(np.concatenate([np.linspace(0.05, 49.9, 4000), *clusters]))
        t = transmission(energies, stack)
        curves[rf"barrier width $b={b}$"] = (energies, t)
        peaks = []
        for e0, cl in zip(levels, clusters, strict=True):
            tc = transmission(cl, stack)
            step = cl[1] - cl[0]
            i0 = int(np.argmax(tc))  # dense scan locates the peak, then refine inside it
            res = minimize_scalar(
                lambda e, s=stack: -transmission(e, s)[0],
                bounds=(cl[i0] - 2 * step, cl[i0] + 2 * step),
                method="bounded",
                options={"xatol": 1e-13},
            )
            peaks.append(
                {
                    "well_level": float(e0),
                    "peak_energy": float(res.x),
                    "relative_shift": float((res.x - e0) / e0),
                    "peak_T": float(-res.fun),
                    "fwhm": fwhm(cl, tc),
                }
            )
        resonance_record[str(b)] = peaks
    merged = np.unique(np.concatenate([c[0] for c in curves.values()]))
    save_both(
        lambda t: plot_double_barrier(
            merged,
            {k: np.interp(merged, e, tt) for k, (e, tt) in curves.items()},
            fw.analytic_energies(fw.n_bound) + 50.0,
            t,
        ),
        "tunnelling_double_barrier",
        FIGURES,
    )
    record["double_barrier"] = resonance_record
    return resonance_record


def superlattice_minibands():
    e_sl = np.linspace(0.005, 19.995, 400000)
    sl_curves = {n: transmission(e_sl, superlattice(n, 20.0, 0.5, 1.5)) for n in (2, 3, 4, 6)}
    save_both(lambda t: plot_superlattice(e_sl, sl_curves, t), "tunnelling_superlattice", FIGURES)


def smooth_barrier(record):
    v_pt, alpha = 5.0, 1.0
    xs = np.linspace(-15, 15, 60001)
    vs = v_pt / np.cosh(alpha * xs) ** 2
    e_curve = np.linspace(0.15, 6.0, 300)
    exact_curve = poschl_teller_transmission(e_curve, v_pt, alpha)
    wkb_curve = np.array([wkb_transmission(e, xs, vs) for e in e_curve])
    grid3 = Grid1D(-12.0, 12.0, 3200)
    v3 = v_pt / np.cosh(alpha * grid3.x) ** 2
    e_g = np.linspace(0.3, 6.0, 12)
    t_g = np.array([scatter_on_grid(grid3, v3, float(e)).transmission for e in e_g])
    save_both(
        lambda t: plot_smooth_barrier(e_curve, exact_curve, e_g, t_g, wkb_curve, t),
        "tunnelling_smooth",
        FIGURES,
    )
    e_cmp = np.array([0.2, 0.5, 1.0, 2.0, 3.0])
    exact_cmp = poschl_teller_transmission(e_cmp, v_pt, alpha)
    wkb_cmp = np.array([wkb_transmission(e, xs, vs) for e in e_cmp])
    record["smooth_barrier"] = {
        "energies": e_cmp.tolist(),
        "exact": exact_cmp.tolist(),
        "wkb": wkb_cmp.tolist(),
        "wkb_over_exact": (wkb_cmp / exact_cmp).tolist(),
        "max_abs_error_grid_N3200": float(
            np.max(np.abs(t_g - poschl_teller_transmission(e_g, v_pt, alpha)))
        ),
    }
    return alpha, v_pt


def grid_convergence(alpha, barrier, record, v_pt):
    sq_e = np.array([0.98, 1.5, 3.0])
    sq_ref = transmission(sq_e, barrier)
    hs_sq, err_sq = [], []
    for mm in (10, 20, 40, 80, 160):
        g = Grid1D(0.0, 5.0, 5 * mm - 1)
        v = barrier.averaged_on(g)
        errs = [
            abs(scatter_on_grid(g, v, float(e)).transmission - r)
            for e, r in zip(sq_e, sq_ref, strict=True)
        ]
        hs_sq.append(g.spacing)
        err_sq.append(max(errs))
    pt_e = np.array([1.0, 4.0, 7.0])
    pt_ref = poschl_teller_transmission(pt_e, v_pt, alpha)
    hs_pt, err_pt = [], []
    for n in (200, 400, 800, 1600, 3200):
        g = Grid1D(-12.0, 12.0, n)
        v = v_pt / np.cosh(alpha * g.x) ** 2
        errs = [
            abs(scatter_on_grid(g, v, float(e)).transmission - r)
            for e, r in zip(pt_e, pt_ref, strict=True)
        ]
        hs_pt.append(g.spacing)
        err_pt.append(max(errs))
    hs = np.array(hs_sq)
    save_both(
        lambda t: plot_scattering_convergence(
            hs, {"square barrier (edges on grid points)": np.array(err_sq)}, t
        ),
        "tunnelling_convergence_square",
        FIGURES,
    )
    hs_p = np.array(hs_pt)
    save_both(
        lambda t: plot_scattering_convergence(
            hs_p, {r"smooth barrier $V_0/\cosh^2x$": np.array(err_pt)}, t
        ),
        "tunnelling_convergence_smooth",
        FIGURES,
    )
    order_sq = float(np.polyfit(np.log(hs), np.log(err_sq), 1)[0])
    order_pt = float(np.polyfit(np.log(hs_p), np.log(err_pt), 1)[0])
    record["convergence"] = {
        "square": {"h": hs.tolist(), "max_error": err_sq, "order": order_sq},
        "smooth": {"h": hs_p.tolist(), "max_error": err_pt, "order": order_pt},
    }
    return order_pt, order_sq


def print_summary(kappa, order_pt, order_sq, record, resonance_record, slope):
    sq = record["square_spectrum"]
    print(
        f"square barrier, h={sq['h']}: "
        f"max |T_grid - T_TM| = {sq['max_abs_error_vs_transfer_matrix']:.2e}"
    )
    print(
        f"transfer matrix vs closed form: {sq['max_abs_diff_transfer_matrix_vs_closed_form']:.2e}"
    )
    st = record["scattering_state"]
    print(
        f"state E={st['energy']}: T grid {st['T_grid']:.5f} exact {st['T_exact']:.5f}  "
        f"R+T-1 {st['R_plus_T_minus_1']:.1e}  |psi|^2 left in "
        f"[{st['min_density_left']:.3f}, {st['max_density_left']:.3f}]"
    )
    print(f"ln T slope {slope:.6f} vs -2kappa {-2 * kappa:.6f}")
    for b, peaks in resonance_record.items():
        print(f"double barrier b={b}:")
        for k, p in enumerate(peaks, start=1):
            print(
                f"  n={k}: level {p['well_level']:.5f} peak {p['peak_energy']:.5f} "
                f"shift {p['relative_shift']:+.2e} peak T {p['peak_T']:.6f} FWHM {p['fwhm']:.2e}"
            )
    sb = record["smooth_barrier"]
    print(
        "WKB/exact:",
        np.round(sb["wkb_over_exact"], 3),
        " grid max err (N=3200):",
        f"{sb['max_abs_error_grid_N3200']:.1e}",
    )
    print(f"convergence orders: square {order_sq:.3f}, smooth {order_pt:.3f}")


def main() -> None:
    record: dict = {}
    barrier = barrier_spectrum(record)
    scattering_state(record)
    kappa, slope = width_dependence(record)
    resonance_record = double_barrier_resonances(record)
    superlattice_minibands()
    alpha, v_pt = smooth_barrier(record)
    order_pt, order_sq = grid_convergence(alpha, barrier, record, v_pt)
    print_summary(kappa, order_pt, order_sq, record, resonance_record, slope)
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "tunnelling_study.json").write_text(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
