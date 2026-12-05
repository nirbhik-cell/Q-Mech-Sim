"""Spin-1/2 figures, studies and validation data.

Usage:  python scripts/spin_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/spin_study.json.
Dimensionless units (hbar = 1) unless stated.
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

from quantum_mechanics.constants import JOULE_PER_EV
from quantum_mechanics.spin import (
    PAULI,
    UP,
    bloch_vector,
    eigenstate,
    electron_gyromagnetic_ratio,
    evolve_spin,
    larmor_bloch_vector,
    measure,
    measurement_probabilities,
    precession_hamiltonian,
    rabi_probability,
    rabi_state,
    rotating_field_hamiltonian,
    rotation,
    spin_operators,
    spin_uncertainty,
    state_from_bloch,
    transition_probability,
)
from quantum_mechanics.units import si
from quantum_mechanics.visualization import (
    plot_bloch_trajectories,
    plot_larmor,
    plot_rabi,
    plot_rabi_lineshape,
    plot_spin_convergence,
    plot_spinor_rotation,
    plot_stern_gerlach,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"


def fitted_order(x: np.ndarray, err: np.ndarray) -> float:
    return float(np.polyfit(np.log(x), np.log(err), 1)[0])


def pauli_algebra(record):
    eps = np.zeros((3, 3, 3))
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[i, j, k], eps[j, i, k] = 1.0, -1.0
    ident = np.eye(2)
    product_err = comm_err = anti_err = 0.0
    for i, j in itertools.product(range(3), range(3)):
        rhs = (ident if i == j else 0 * ident) + 1j * sum(eps[i, j, k] * PAULI[k] for k in range(3))
        product_err = max(product_err, np.max(np.abs(PAULI[i] @ PAULI[j] - rhs)))
        comm = PAULI[i] @ PAULI[j] - PAULI[j] @ PAULI[i]
        comm_err = max(
            comm_err, np.max(np.abs(comm - 2j * sum(eps[i, j, k] * PAULI[k] for k in range(3))))
        )
        anti = PAULI[i] @ PAULI[j] + PAULI[j] @ PAULI[i]
        anti_err = max(anti_err, np.max(np.abs(anti - 2 * (i == j) * ident)))
    sx, sy, sz = spin_operators()
    s_squared = sx @ sx + sy @ sy + sz @ sz
    record["pauli"] = {
        "product_residual": float(product_err),
        "commutator_residual": float(comm_err),
        "anticommutator_residual": float(anti_err),
        "s_squared_residual": float(np.max(np.abs(s_squared - 0.75 * ident))),
    }
    print("pauli", record["pauli"])
    return sx, sy, sz


def larmor_precession(record):
    omega_vec = np.array([0.6, 0.0, 0.8])  # |omega| = 1
    ham = precession_hamiltonian(omega_vec)
    psi_x = eigenstate((1, 0, 0))
    psi_z_tilt = state_from_bloch(np.pi / 2.5, 0.3)
    t_end = 4 * np.pi  # two precession periods
    n_steps = 600
    paths, comp = [], None
    for label, psi0 in (("start along +x", psi_x), ("start at 72° from z", psi_z_tilt)):
        tr = evolve_spin(ham, psi0, t_end, n_steps)
        exact = np.array([larmor_bloch_vector(bloch_vector(psi0), omega_vec, t) for t in tr.times])
        paths.append((label, tr.bloch))
        if comp is None:
            comp = (tr.times, tr.bloch, exact)
        record.setdefault("larmor", {})[label] = {
            "max_bloch_error": float(np.max(np.abs(tr.bloch - exact))),
            "norm_error": tr.norm_error,
            "max_bloch_length_error": float(np.max(np.abs(np.linalg.norm(tr.bloch, axis=1) - 1))),
        }
    save_both(
        lambda th: plot_bloch_trajectories(
            [*paths, ("field direction", np.array([np.zeros(3), omega_vec]))],
            th,
            title="Larmor precession about the field direction (two periods)",
        ),
        "spin_bloch_larmor",
        FIGURES,
    )
    save_both(lambda th: plot_larmor(*comp, 1.0, th), "spin_larmor_components", FIGURES)
    print("larmor", record["larmor"])
    return psi_x


def electron_in_one_tesla(psi_x, record):
    units = si()
    gamma = electron_gyromagnetic_ratio()
    b_field = 1.0
    w_si = gamma * b_field
    h_si = precession_hamiltonian((0.0, 0.0, w_si), units)
    period = 2 * np.pi / w_si
    tr_si = evolve_spin(h_si, psi_x, period, 200, units=units)
    record["electron_1T"] = {
        "gamma_rad_per_s_per_T": gamma,
        "larmor_frequency_GHz": w_si / (2 * np.pi) / 1e9,
        "larmor_period_ps": period * 1e12,
        "state_return_error": float(np.max(np.abs(tr_si.bloch[-1] - tr_si.bloch[0]))),
        "energy_splitting_ueV": float(units.hbar * w_si / JOULE_PER_EV * 1e6),
    }
    print("electron 1T", record["electron_1T"])


def rabi_oscillations(record):
    w0, w1 = 2.0, 0.3
    t_total = 40.0
    n_rabi = 4000
    curves = []
    rabi_err = 0.0
    for delta in (0.0, 0.15, 0.3, 0.6):
        drive = w0 - delta
        tr = evolve_spin(rotating_field_hamiltonian(w0, w1, drive), UP, t_total, n_rabi)
        num = np.abs(tr.states[:, 1]) ** 2
        ex = rabi_probability(tr.times, delta, w1)
        rabi_err = max(rabi_err, float(np.max(np.abs(num - ex))))
        label = rf"$\Delta/\omega_1={delta / w1:g}$"
        curves.append((label, num, ex))
    save_both(lambda th: plot_rabi(tr.times, curves, th), "spin_rabi", FIGURES)
    record["rabi"] = {
        "max_probability_error": rabi_err,
        "steps": n_rabi,
        "omega0": w0,
        "omega1": w1,
    }
    print("rabi max error", rabi_err)
    return w0, w1


def rabi_lineshape(record, w0, w1):
    t_pi = np.pi / w1
    deltas = np.linspace(-3 * w1, 3 * w1, 400)
    omega_gen = np.hypot(deltas, w1)
    exact_line = (w1 / omega_gen) ** 2 * np.sin(omega_gen * t_pi / 2) ** 2
    d_num = np.linspace(-3 * w1, 3 * w1, 25)
    p_num = []
    for d in d_num:
        tr = evolve_spin(rotating_field_hamiltonian(w0, w1, w0 - d), UP, t_pi, 400)
        p_num.append(abs(tr.states[-1][1]) ** 2)
    p_num = np.array(p_num)
    save_both(
        lambda th: plot_rabi_lineshape(deltas, exact_line, d_num, p_num, w1, th),
        "spin_rabi_lineshape",
        FIGURES,
    )
    record["rabi_lineshape"] = {
        "pi_pulse_on_resonance": float(p_num[len(p_num) // 2]),
        "max_error_vs_exact": float(
            np.max(
                np.abs(
                    p_num
                    - (w1 / np.hypot(d_num, w1)) ** 2 * np.sin(np.hypot(d_num, w1) * t_pi / 2) ** 2
                )
            )
        ),
    }
    print("lineshape", record["rabi_lineshape"])


def integrator_order(record):
    w0c, w1c, wdc = 2.0, 0.3, 1.8
    t_c = 20.0
    ns = np.array([50, 100, 200, 400, 800])
    errors: dict[str, np.ndarray] = {}
    exact_state = rabi_state(t_c, w0c, w1c, wdc)
    norm_err = {}
    for method in ("midpoint", "magnus4"):
        errs = []
        for n in ns:
            tr = evolve_spin(rotating_field_hamiltonian(w0c, w1c, wdc), UP, t_c, int(n), method)
            errs.append(float(np.max(np.abs(tr.states[-1] - exact_state))))
            norm_err[method] = tr.norm_error
        errors[method] = np.array(errs)
    orders = {k: fitted_order(1.0 / ns, v) for k, v in errors.items()}
    save_both(lambda th: plot_spin_convergence(ns, errors, orders, th), "spin_convergence", FIGURES)
    record["convergence"] = {
        "steps": ns.tolist(),
        "errors": {k: v.tolist() for k, v in errors.items()},
        "orders": orders,
        "norm_error": norm_err,
    }
    print("orders", orders, errors)


def spinor_rotation(record):
    angles = np.linspace(0, 4 * np.pi, 401)
    start = (UP + eigenstate((0, 0, -1))) / np.sqrt(2)
    amp = np.array([(rotation((0, 0, 1), a) @ start)[0] * np.sqrt(2) for a in angles])
    prob = np.array([abs(np.vdot(start, rotation((0, 0, 1), a) @ start)) ** 2 for a in angles])
    save_both(
        lambda th: plot_spinor_rotation(angles, amp, prob, th), "spin_spinor_rotation", FIGURES
    )
    u2pi = rotation((1, 2, 2), 2 * np.pi)
    u4pi = rotation((1, 2, 2), 4 * np.pi)
    record["spinor"] = {
        "two_pi_rotation_minus_identity_residual": float(np.max(np.abs(u2pi + np.eye(2)))),
        "four_pi_rotation_identity_residual": float(np.max(np.abs(u4pi - np.eye(2)))),
        "bloch_vector_after_2pi": bloch_vector(rotation((0, 0, 1), 2 * np.pi) @ start).tolist(),
        "amplitude_at_2pi": [float(np.real(amp[200])), float(np.imag(amp[200]))],
        "overlap_at_2pi": float(prob[200]),
    }
    print("spinor", record["spinor"])


def stern_gerlach(record):
    rng = np.random.default_rng(20240607)
    shots = 4000
    s_angles = np.linspace(0, np.pi, 13)
    freq, errs_mc, zs = [], [], []
    for a in s_angles:
        n_axis = (np.sin(a), 0.0, np.cos(a))
        plus = sum(measure(UP, n_axis, rng)[0] == +1 for _ in range(shots))
        p_exact = transition_probability((0, 0, 1), n_axis)
        p_hat = plus / shots
        sigma = np.sqrt(max(p_exact * (1 - p_exact), 1e-12) / shots)
        freq.append(p_hat)
        errs_mc.append(np.sqrt(max(p_hat * (1 - p_hat), 1.0 / shots) / shots))
        zs.append((p_hat - p_exact) / sigma if 0 < p_exact < 1 else 0.0)
    a_fine = np.linspace(0, np.pi, 200)
    save_both(
        lambda th: plot_stern_gerlach(
            a_fine, np.cos(a_fine / 2) ** 2, s_angles, np.array(freq), np.array(errs_mc), shots, th
        ),
        "spin_stern_gerlach",
        FIGURES,
    )
    # z -> x -> z sequence
    p_chain = measurement_probabilities(eigenstate((1, 0, 0)), (0, 0, 1))
    n_seq = 20000
    down = 0
    for _ in range(n_seq):
        _, state = measure(UP, (1, 0, 0), rng)
        out, _ = measure(state, (0, 0, 1), rng)
        down += out == -1
    record["stern_gerlach"] = {
        "shots": shots,
        "angles_over_pi": (s_angles / np.pi).tolist(),
        "frequencies": freq,
        "z_scores": zs,
        "max_abs_z": float(np.max(np.abs(zs))),
        "sequential_z_x_z_down_probability_exact": p_chain[1],
        "sequential_z_x_z_down_frequency": down / n_seq,
        "sequential_shots": n_seq,
    }
    print("stern-gerlach max |z|", np.max(np.abs(zs)), "sequence", down / n_seq)


def spin_uncertainty_checks(record, sx, sy, sz):
    margin = np.inf
    sum_rule = 0.0
    for theta, phi in itertools.product(np.linspace(0, np.pi, 11), np.linspace(0, 2 * np.pi, 13)):
        psi = state_from_bloch(theta, phi)
        dsx, dsy, dsz = (spin_uncertainty(psi, s) for s in (sx, sy, sz))
        bound = 0.5 * abs(np.real(np.vdot(psi, sz @ psi)))
        margin = min(margin, dsx * dsy - bound)
        sum_rule = max(sum_rule, abs(dsx**2 + dsy**2 + dsz**2 - 0.5))
    record["uncertainty"] = {
        "min_of_dSx_dSy_minus_bound": float(margin),
        "max_sum_rule_residual": float(sum_rule),
    }
    print("uncertainty", record["uncertainty"])


def main() -> None:
    record: dict = {}
    sx, sy, sz = pauli_algebra(record)
    psi_x = larmor_precession(record)
    electron_in_one_tesla(psi_x, record)
    w0, w1 = rabi_oscillations(record)
    rabi_lineshape(record, w0, w1)
    integrator_order(record)
    spinor_rotation(record)
    stern_gerlach(record)
    spin_uncertainty_checks(record, sx, sy, sz)
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "spin_study.json").write_text(json.dumps(record, indent=2))
    print("wrote figures and results/data/spin_study.json")


if __name__ == "__main__":
    main()
