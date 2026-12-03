"""Phase 3: finite square well figures, convergence study and validation data.

Usage:  python scripts/finite_well_study.py
Writes PNGs (light and dark) to results/figures/ and JSON to results/data/.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.observables import norm_squared
from quantum_mechanics.systems import FiniteSquareWell
from quantum_mechanics.visualization import (
    plot_alignment_effect,
    plot_eigenfunctions,
    plot_energy_comparison,
    plot_energy_levels,
    plot_error_vs_spacing,
    plot_graphical_solution,
    plot_infinite_limit,
    plot_levels_vs_depth,
    plot_penetration,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

N_POINTS = 3200
A, V0 = 1.0, 50.0  # hbar = m = 1, so z0 = a sqrt(2 V0) = 10 and there are 7 bound states


def main() -> None:
    well = FiniteSquareWell(half_width=A, depth=V0)
    n_bound = well.n_bound
    exact = well.analytic_energies(n_bound)
    result = well.solve(N_POINTS, n_states=n_bound)
    xw = result.grid.x_with_walls
    full = result.grid.pad_with_walls(result.states)

    save_both(
        lambda t: plot_eigenfunctions(
            result,
            analytic=well.analytic_wavefunction,
            theme=t,
            x_scale=A,
            psi_scale=np.sqrt(A),
            xlabel=r"$x/a$",
            xlim=(-3.0, 3.0),
            title=r"Finite well: $\psi_n(x)\sqrt{a}$, numerical vs exact (all 7 bound states)",
        ),
        "finite_well_eigenfunctions",
        FIGURES,
    )

    save_both(
        lambda t: plot_energy_levels(
            xw,
            well.potential(xw),
            result.energies,
            full,
            theme=t,
            x_scale=A,
            energy_scale=V0,
            energy_label=r"energy $E/V_0$",
            xlabel=r"$x/a$",
            wavefunction_height=0.06,
            xlim=(-3.0, 3.0),
            ylim=(-1.0, 0.1),
            title=rf"Finite well, $z_0={well.z0:.0f}$: {n_bound} bound states",
        ),
        "finite_well_levels",
        FIGURES,
    )

    save_both(lambda t: plot_graphical_solution(well, t), "finite_well_graphical", FIGURES)

    save_both(
        lambda t: plot_energy_comparison(
            np.arange(1, n_bound + 1),
            result.energies,
            exact,
            theme=t,
            energy_unit_label=r"$V_0$",
            energy_scale=V0,
            exact_label="exact (transcendental)",
        ),
        "finite_well_energy_comparison",
        FIGURES,
    )

    z0_grid = np.linspace(0.05, 12.0, 400)
    spectra = []
    for z0 in z0_grid:
        w = FiniteSquareWell(half_width=1.0, depth=z0**2 / 2.0, box_half_width=10.0)
        spectra.append(w.analytic_energies(w.n_bound) / w.depth)
    save_both(lambda t: plot_levels_vs_depth(z0_grid, spectra, t), "finite_well_depth", FIGURES)

    fine = well.solve(6400, n_states=n_bound)
    save_both(
        lambda t: plot_penetration(well, fine, (1, 3, 5), t), "finite_well_penetration", FIGURES
    )

    z0_inf = np.array([3, 5, 8, 12, 20, 35, 60, 100, 200, 400], dtype=float)
    ratios = []
    for z0 in z0_inf:
        w = FiniteSquareWell(half_width=1.0, depth=z0**2 / 2.0, box_half_width=10.0)
        ratios.append((w.analytic_energies(1)[0] + w.depth) / w.infinite_well_energies(1)[0])
    ratios = np.array(ratios)
    save_both(
        lambda t: plot_infinite_limit(z0_inf, ratios, t), "finite_well_infinite_limit", FIGURES
    )

    # convergence: box 6a and N + 1 = 12 m keep the edge on a grid point at every refinement
    aligned_box = FiniteSquareWell(half_width=A, depth=V0, box_half_width=6.0)
    n_aligned = [12 * m - 1 for m in (25, 50, 100, 200, 400, 800)]
    study = energy_convergence(aligned_box, n_aligned, n_states=5)
    save_both(
        lambda t: plot_error_vs_spacing(
            study,
            t,
            spacing_scale=A,
            spacing_label=r"grid spacing $h/a$",
            title="Finite well: second-order convergence (edge on a grid point)",
        ),
        "finite_well_convergence",
        FIGURES,
    )

    # alignment: same box, arbitrary N, ground-state coefficient of h^2
    n_arbitrary = np.unique(np.round(np.logspace(np.log10(600), np.log10(4000), 30)).astype(int))
    e1_exact = aligned_box.analytic_energies(1)[0]

    def coefficient(n: int) -> float:
        r = aligned_box.solve(int(n), n_states=1)
        return float((r.energies[0] - e1_exact) / abs(e1_exact) / (r.grid.spacing / A) ** 2)

    coeff_arbitrary = np.array([coefficient(n) for n in n_arbitrary])
    n_aligned_dense = np.array([12 * m - 1 for m in range(50, 340, 20)])
    coeff_aligned = np.array([coefficient(n) for n in n_aligned_dense])
    save_both(
        lambda t: plot_alignment_effect(
            n_arbitrary, coeff_arbitrary, n_aligned_dense, coeff_aligned, t
        ),
        "finite_well_alignment",
        FIGURES,
    )

    rel = well.relative_energy_errors(result)
    errs = well.eigenfunction_errors(result)
    print("n  E_num/V0   E_exact/V0  rel.err   P_out(exact)  kappa^-1/a")
    for k in range(n_bound):
        print(
            f"{k + 1}  {result.energies[k] / V0:9.5f}  {exact[k] / V0:9.5f}  {rel[k]:9.2e}"
            f"  {well.probability_outside(k + 1):10.5f}  {well.penetration_depth(k + 1) / A:8.4f}"
        )
    print("aligned orders:", np.array2string(study.orders, precision=4))
    print("ground-state h^2 coefficient, aligned:", np.array2string(coeff_aligned[:3], precision=4))
    print(
        f"ground-state h^2 coefficient, arbitrary N: "
        f"min {coeff_arbitrary.min():.4f} max {coeff_arbitrary.max():.4f}"
    )
    print(
        "infinite-limit ratio:",
        dict(zip(z0_inf.tolist(), np.round(ratios, 5).tolist(), strict=True)),
    )

    record = {
        "half_width": A,
        "depth": V0,
        "z0": well.z0,
        "n_bound": n_bound,
        "n_points": N_POINTS,
        "box_half_width": well.box_half_width,
        "energies_numerical": result.energies.tolist(),
        "energies_exact": exact.tolist(),
        "relative_errors": rel.tolist(),
        "max_eigenfunction_error": errs.tolist(),
        "norms": [norm_squared(result.states[:, k], result.grid.spacing) for k in range(n_bound)],
        "probability_outside": [well.probability_outside(n) for n in range(1, n_bound + 1)],
        "penetration_depth_over_a": [well.penetration_depth(n) / A for n in range(1, n_bound + 1)],
        "convergence_aligned": study.to_dict(),
        "coefficient_arbitrary_N": {
            "n_points": n_arbitrary.tolist(),
            "values": coeff_arbitrary.tolist(),
        },
        "coefficient_aligned": {
            "n_points": n_aligned_dense.tolist(),
            "values": coeff_aligned.tolist(),
        },
        "infinite_limit": {"z0": z0_inf.tolist(), "ratio": ratios.tolist()},
    }
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "finite_well_study.json").write_text(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
