"""Phase 7: density matrices, channels and decoherence: figures, studies and validation data.

Usage:  python scripts/decoherence_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/decoherence_study.json.
Dimensionless units (hbar = 1).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from quantum_mechanics.density import (
    amplitude_damping,
    bell_state,
    bit_flip,
    bloch_map,
    bloch_solution,
    bloch_vector_from_rho,
    concurrence,
    decoherence_factor,
    density_matrix,
    dephasing,
    depolarizing,
    entanglement_entropy,
    evolve_density_series,
    joint_state,
    lindbladian,
    purity,
    reduced_system_state,
    relaxation_jumps,
    steady_state,
    unvectorise,
    validity_defects,
    vectorise,
    von_neumann_entropy,
)
from quantum_mechanics.spin import PAULI
from quantum_mechanics.visualization import (
    plot_central_spin,
    plot_channel_images,
    plot_damped_rabi,
    plot_entanglement_decay,
    plot_relaxation,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

SX, SY, SZ = PAULI


def local_noise(rho: np.ndarray, channel) -> np.ndarray:
    """The same channel applied independently to each of two qubits."""
    return channel.acting_on(1, [2, 2]).apply(channel.acting_on(0, [2, 2]).apply(rho))


def main() -> None:
    record: dict = {}
    plus = np.array([1.0, 1.0]) / np.sqrt(2.0)

    # ---------------------------------------------------------------------- channels
    channels = [
        ("dephasing, p = 0.25", dephasing(0.25)),
        ("bit flip, p = 0.25", bit_flip(0.25)),
        ("depolarizing, p = 0.4", depolarizing(0.4)),
        ("amplitude damping, g = 0.6", amplitude_damping(0.6)),
    ]
    panels, checks = [], {}
    rng = np.random.default_rng(7)
    for title, ch in channels:
        m, c = bloch_map(ch)
        panels.append((title, m, c))
        worst = 0.0
        for _ in range(200):
            v = rng.normal(size=2) + 1j * rng.normal(size=2)
            out = ch.apply(density_matrix(v))
            worst = max(worst, max(validity_defects(out)))
        checks[title] = {
            "completeness_defect": ch.completeness_defect(),
            "min_choi_eigenvalue": float(np.linalg.eigvalsh(ch.choi()).min()),
            "worst_validity_defect_200_random_states": float(worst),
        }
    save_both(lambda th: plot_channel_images(panels, th), "density_channels", FIGURES)
    record["channels"] = checks
    print("channels", checks)

    # ------------------------------------------------------- relaxation with precession
    omega, t1, t2, s_eq = 2.0, 6.0, 4.0, -0.6
    ham = 0.5 * omega * SZ
    sup = lindbladian(ham, relaxation_jumps(t1, t2, s_eq))
    times = np.linspace(0.0, 20.0, 401)
    rho0 = density_matrix(plus)
    series = evolve_density_series(rho0, sup, times)
    lin = np.array([bloch_vector_from_rho(r) for r in series])
    exact = np.array(
        [bloch_solution([1.0, 0.0, 0.0], (0, 0, omega), t1, t2, t, s_eq) for t in times]
    )
    pur = np.array([purity(r) for r in series])
    ent = np.array([von_neumann_entropy(r) for r in series])
    save_both(
        lambda th: plot_relaxation(times, lin, exact, pur, ent, th), "density_relaxation", FIGURES
    )
    # independent cross-check: integrate the master equation numerically
    sol = solve_ivp(
        lambda _t, y: sup @ y,
        (0.0, 20.0),
        vectorise(rho0),
        t_eval=[20.0],
        rtol=1e-11,
        atol=1e-13,
        method="DOP853",
    )
    # fitted decay times from the numerical solution
    coherence = np.abs(series[:, 0, 1])
    fit_t2 = -1.0 / np.polyfit(times, np.log(coherence), 1)[0]
    long_z = lin[:, 2] - s_eq
    fit_t1 = -1.0 / np.polyfit(times, np.log(np.abs(long_z)), 1)[0]
    stat = steady_state(sup)
    record["relaxation"] = {
        "omega": omega,
        "t1": t1,
        "t2": t2,
        "s_eq": s_eq,
        "max_lindblad_minus_bloch": float(np.max(np.abs(lin - exact))),
        "max_ode_minus_expm": float(np.max(np.abs(unvectorise(sol.y[:, -1], 2) - series[-1]))),
        "fitted_t1": float(fit_t1),
        "fitted_t2": float(fit_t2),
        "max_validity_defect": float(max(max(validity_defects(r)) for r in series)),
        "steady_state_sz": float(bloch_vector_from_rho(stat)[2]),
    }
    print("relaxation", record["relaxation"])

    # thermal steady state: rates down = G (n + 1), up = G n
    temps = np.array([0.2, 0.5, 1.0, 2.0, 5.0])  # in units of hbar omega / k_B
    thermal = []
    for kt in temps:
        n_bose = 1.0 / np.expm1(1.0 / kt)
        jumps = [
            (0.3 * (n_bose + 1), np.array([[0, 0], [1, 0]])),
            (0.3 * n_bose, np.array([[0, 1], [0, 0]])),
        ]
        rho_ss = steady_state(lindbladian(0.5 * SZ, jumps))
        thermal.append(
            {
                "kT_over_hbar_omega": float(kt),
                "population_ratio_up_over_down": float(np.real(rho_ss[0, 0] / rho_ss[1, 1])),
                "boltzmann": float(np.exp(-1.0 / kt)),
            }
        )
    record["thermal"] = thermal
    print("thermal", thermal)

    # ------------------------------------------------------------------- damped Rabi
    omega1 = 1.0
    t_r = np.linspace(0.0, 20.0, 401)
    curves, rabi_err = [], 0.0
    up = density_matrix([1.0, 0.0])
    for tt in (2.0, 6.0, 20.0):
        sup_r = lindbladian(0.5 * omega1 * SX, relaxation_jumps(tt, tt, 0.0))
        sz = np.array([np.real(np.trace(r @ SZ)) for r in evolve_density_series(up, sup_r, t_r)])
        ex = np.exp(-t_r / tt) * np.cos(omega1 * t_r)
        rabi_err = max(rabi_err, float(np.max(np.abs(sz - ex))))
        curves.append((rf"$T_1=T_2={tt:g}$", sz, ex))
    save_both(lambda th: plot_damped_rabi(t_r, curves, th), "density_damped_rabi", FIGURES)
    record["damped_rabi"] = {"max_error": rabi_err}
    print("damped rabi", rabi_err)

    # ----------------------------------------------------------- entanglement decay
    gt = np.linspace(0.0, 2.0, 121)
    phi = density_matrix(bell_state(0))
    psi = density_matrix(bell_state(2))
    alpha, beta = np.sqrt(0.2), np.sqrt(0.8)
    esd = density_matrix(np.array([beta, 0, 0, alpha]))
    p_deph = 0.5 * (1.0 - np.exp(-gt))
    g_ad = 1.0 - np.exp(-gt)
    cases = [
        (
            r"$\Phi^+$, dephasing",
            np.array([concurrence(local_noise(phi, dephasing(p))) for p in p_deph]),
            np.exp(-2 * gt),
        ),
        (
            r"$\Psi^+$, amplitude damping",
            np.array([concurrence(local_noise(psi, amplitude_damping(g))) for g in g_ad]),
            1.0 - g_ad,
        ),
        (
            r"$\Phi^+$, amplitude damping",
            np.array([concurrence(local_noise(phi, amplitude_damping(g))) for g in g_ad]),
            (1.0 - g_ad) ** 2,
        ),
        (
            r"$\sqrt{0.8}|\uparrow\uparrow\rangle+\sqrt{0.2}|\downarrow\downarrow\rangle$, "
            "amplitude damping",
            np.array([concurrence(local_noise(esd, amplitude_damping(g))) for g in g_ad]),
            np.maximum(0.0, 2 * (1 - g_ad) * (alpha * beta - g_ad * beta**2)),
        ),
    ]
    save_both(lambda th: plot_entanglement_decay(gt, cases, th), "density_entanglement", FIGURES)
    record["entanglement"] = {
        "max_error_each": [float(np.max(np.abs(n - e))) for _, n, e in cases],
        "sudden_death_gamma": float(alpha / beta),
        "sudden_death_gamma_t": float(-np.log(1 - alpha / beta)),
        "bell_entanglement_entropy_bits": float(
            entanglement_entropy(bell_state(0), [2, 2], [0]) / np.log(2)
        ),
        "bell_global_purity": purity(phi),
        "bell_reduced_purity": 0.5,
    }
    print("entanglement", record["entanglement"])

    # ---------------------------------------------------------------- central spin
    t_c = np.linspace(0.0, 12.0, 241)
    couplings_all = np.random.default_rng(11).uniform(0.2, 1.0, size=12)
    series_c, errs, pur_c = [], [], []
    for n in (1, 3, 6, 12):
        g = couplings_all[:n]
        formula = np.array([decoherence_factor(g, t) for t in t_c])
        full = np.array([reduced_system_state(plus, g, t)[0, 1] / 0.5 for t in t_c])
        errs.append(float(np.max(np.abs(full - formula))))
        series_c.append((n, formula, full))
        pur_c.append(float(abs(np.linalg.norm(joint_state(plus, g, 5.0)) - 1.0)))
    g12 = couplings_all
    envelope = np.exp(-0.5 * np.sum(g12**2) * t_c**2)
    save_both(
        lambda th: plot_central_spin(t_c, series_c, envelope, th), "density_central_spin", FIGURES
    )
    late = {}
    for n, formula, _ in series_c:
        window = t_c > 4.0
        late[str(n)] = float(np.mean(np.abs(formula[window])))
    early = t_c <= 0.5
    record["central_spin"] = {
        "couplings": couplings_all.tolist(),
        "max_full_minus_product": errs,
        "mean_coherence_after_t4": late,
        "max_gaussian_error_t_below_0.5": float(
            np.max(np.abs(series_c[-1][1][early] - envelope[early]))
        ),
        "joint_state_norm_defect": max(pur_c),
        "revival_N1_coherence_at_pi_over_g": float(
            abs(decoherence_factor(couplings_all[:1], np.pi / couplings_all[0]))
        ),
    }
    print("central spin", record["central_spin"])

    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "decoherence_study.json").write_text(json.dumps(record, indent=2))
    print("wrote figures and results/data/decoherence_study.json")


if __name__ == "__main__":
    main()
