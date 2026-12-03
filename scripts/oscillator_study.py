"""Phase 2: harmonic oscillator figures, convergence study and validation data.

Usage:  python scripts/oscillator_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.special import erfc

from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.observables import norm_squared, probability_in_interval, uncertainties
from quantum_mechanics.systems import HarmonicOscillator
from quantum_mechanics.visualization import (
    plot_eigenfunctions,
    plot_energy_comparison,
    plot_energy_levels,
    plot_error_vs_spacing,
    plot_probability_densities,
    plot_quantum_vs_classical,
    plot_uncertainty_ladder,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

N_POINTS = 2000
N_STATES = 6


def main() -> None:
    ho = HarmonicOscillator(omega=1.0)  # hbar = m = omega = 1, so l = 1 and E_n = n + 1/2
    ell = ho.oscillator_length
    result = ho.solve(N_POINTS, n_states=N_STATES)
    xw = result.grid.x_with_walls
    full = result.grid.pad_with_walls(result.states)
    view = (-6.0, 6.0)

    save_both(
        lambda t: plot_eigenfunctions(
            result,
            analytic=ho.analytic_wavefunction,
            theme=t,
            first_index=0,
            x_scale=ell,
            psi_scale=1 / np.sqrt(ell),
            xlabel=r"$x/\ell$",
            xlim=view,
            title=r"Oscillator: $\psi_n(x)\sqrt{\ell}$, numerical vs Hermite solution",
        ),
        "oscillator_eigenfunctions",
        FIGURES,
    )

    def levels(theme: str):
        return plot_energy_levels(
            xw,
            ho.potential(xw),
            result.energies,
            full,
            theme=theme,
            x_scale=ell,
            energy_scale=ho.hbar_omega,
            energy_label=r"energy $E/\hbar\omega$",
            xlabel=r"$x/\ell$",
            wavefunction_height=0.4,
            first_index=0,
            xlim=view,
            ylim=(0, N_STATES + 0.2),
            title=r"Oscillator: $V=\frac{1}{2}m\omega^2x^2$, $E_n=\hbar\omega(n+\frac{1}{2})$",
        )

    save_both(levels, "oscillator_levels", FIGURES)

    save_both(
        lambda t: plot_probability_densities(
            result,
            theme=t,
            x_scale=ell,
            density_scale=1 / ell,
            xlabel=r"$x/\ell$",
            density_label=r"$|\psi_n|^2\,\ell$",
        ),
        "oscillator_probability",
        FIGURES,
    )

    n_values = np.arange(N_STATES)
    exact = ho.analytic_energies(N_STATES)
    save_both(
        lambda t: plot_energy_comparison(
            n_values,
            result.energies,
            exact,
            theme=t,
            energy_unit_label=r"$\hbar\omega$",
            energy_scale=ho.hbar_omega,
            exact_label=r"exact $\hbar\omega(n+\frac{1}{2})$",
        ),
        "oscillator_energy_comparison",
        FIGURES,
    )

    # quantum vs classical, needs a high level
    high = ho.solve(3000, n_states=21)
    save_both(
        lambda t: plot_quantum_vs_classical(ho, high, (0, 1, 5, 20), t),
        "oscillator_classical",
        FIGURES,
    )

    unc = [
        uncertainties(result.states[:, k], result.grid.x, result.grid.spacing)
        for k in range(N_STATES)
    ]
    ratios = np.array([u.product_over_minimum for u in unc])
    save_both(
        lambda t: plot_uncertainty_ladder(n_values, ratios, t), "oscillator_uncertainty", FIGURES
    )

    study = energy_convergence(ho, [100, 200, 400, 800, 1600, 3200, 6400], n_states=5)
    save_both(
        lambda t: plot_error_vs_spacing(
            study,
            t,
            spacing_scale=ell,
            first_index=0,
            spacing_label=r"grid spacing $h/\ell$",
            title="Oscillator: second-order convergence of the eigenvalues",
        ),
        "oscillator_convergence",
        FIGURES,
    )

    # forbidden-region probability against n
    wide = HarmonicOscillator(half_width_in_ell=14.0)
    r_wide = wide.solve(4000, n_states=41)
    forb = {}
    for n in (0, 1, 2, 5, 10, 20, 40):
        a = wide.turning_point(n)
        forb[n] = 1.0 - probability_in_interval(r_wide.states[:, n], r_wide.grid.x, -a, a)

    print("level  E_num       E_exact   rel.err   dx*dp/(hbar/2)")
    rel = ho.relative_energy_errors(result)
    for k in range(N_STATES):
        print(
            f"{k:3d}  {result.energies[k]:9.6f}  {exact[k]:7.4f}  {rel[k]:9.2e}  {ratios[k]:8.4f}"
        )
    print("orders:", np.array2string(study.orders, precision=4))
    print("forbidden-region probability:", {n: round(p, 4) for n, p in forb.items()})
    print("erfc(1) =", round(float(erfc(1.0)), 4))

    record = {
        "n_points": N_POINTS,
        "box_half_width_in_ell": 10.0,
        "energies_numerical": result.energies.tolist(),
        "energies_exact": exact.tolist(),
        "relative_errors": rel.tolist(),
        "level_spacings": np.diff(result.energies).tolist(),
        "norms": [norm_squared(result.states[:, k], result.grid.spacing) for k in range(N_STATES)],
        "max_eigenfunction_error": ho.eigenfunction_errors(result).tolist(),
        "uncertainty_product_over_hbar_half": ratios.tolist(),
        "convergence": study.to_dict(),
        "forbidden_probability": {str(n): p for n, p in forb.items()},
        "forbidden_probability_ground_exact": float(erfc(1.0)),
    }
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "oscillator_study.json").write_text(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
