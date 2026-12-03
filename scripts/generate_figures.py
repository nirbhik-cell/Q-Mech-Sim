"""Generate the infinite well eigenfunction, density and energy figures plus validation data.

Usage:  python scripts/generate_figures.py
Writes PNGs (light and dark) to results/figures/ and results/data/infinite_well_spectrum.json.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from quantum_mechanics.observables import norm_squared, uncertainties
from quantum_mechanics.systems import InfiniteSquareWell
from quantum_mechanics.visualization import (
    plot_eigenfunctions,
    plot_energy_comparison,
    plot_energy_levels,
    plot_probability_densities,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

N_POINTS = 500  # interior grid points for the figures
N_STATES = 5
LENGTH = 1.0


def main() -> None:
    well = InfiniteSquareWell(length=LENGTH)
    result = well.solve(N_POINTS, n_states=N_STATES)
    L = well.length
    e1 = well.analytic_energies(1)[0]
    sqrt_inv_l = 1.0 / np.sqrt(L)

    save_both(
        lambda theme: plot_eigenfunctions(
            result,
            analytic=well.analytic_wavefunction,
            theme=theme,
            x_scale=L,
            psi_scale=sqrt_inv_l,
            title=r"Infinite well: $\psi_n(x)\sqrt{L}$, numerical vs exact",
        ),
        "infinite_well_eigenfunctions",
        FIGURES,
    )
    save_both(
        lambda theme: plot_probability_densities(
            result, theme=theme, x_scale=L, density_scale=1.0 / L
        ),
        "infinite_well_probability",
        FIGURES,
    )

    xw = result.grid.x_with_walls
    full = result.grid.pad_with_walls(result.states)

    def levels(theme: str):
        fig = plot_energy_levels(
            xw,
            np.zeros_like(xw),
            result.energies,
            full,
            theme=theme,
            x_scale=L,
            energy_scale=e1,
            wavefunction_height=0.9,
            title="Infinite well: potential, levels and wavefunctions",
        )
        ax = fig.axes[0]
        top = ax.get_ylim()[1]
        ax.vlines([0.0, 1.0], 0, top, color="gray", lw=2.0)
        ax.set_ylim(-0.5, top)
        return fig

    save_both(levels, "infinite_well_levels", FIGURES)

    n = np.arange(1, N_STATES + 1)
    exact = well.analytic_energies(N_STATES)
    save_both(
        lambda theme: plot_energy_comparison(
            n, result.energies, exact, theme=theme, energy_scale=e1
        ),
        "infinite_well_energy_comparison",
        FIGURES,
    )

    # --- validation data -------------------------------------------------------------------------
    rel = well.relative_energy_errors(result)
    gram = result.states.T @ result.states * result.grid.spacing
    unc = [
        uncertainties(result.states[:, k], result.grid.x, result.grid.spacing)
        for k in range(N_STATES)
    ]
    record = {
        "n_points": N_POINTS,
        "length": L,
        "units": well.units.name,
        "energies_numerical": result.energies.tolist(),
        "energies_exact": exact.tolist(),
        "relative_errors": rel.tolist(),
        "norms": [norm_squared(result.states[:, k], result.grid.spacing) for k in range(N_STATES)],
        "max_orthogonality_defect": float(np.max(np.abs(gram - np.eye(N_STATES)))),
        "uncertainty_product_over_hbar_half": [u.product_over_minimum for u in unc],
        "max_eigenfunction_error": [
            float(
                np.max(
                    np.abs(result.states[:, k] - well.analytic_wavefunction(k + 1, result.grid.x))
                )
            )
            for k in range(N_STATES)
        ],
    }
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "infinite_well_spectrum.json").write_text(json.dumps(record, indent=2))
    print("wrote figures to", FIGURES)
    print("relative energy errors:", np.array2string(rel, precision=3))


if __name__ == "__main__":
    main()
