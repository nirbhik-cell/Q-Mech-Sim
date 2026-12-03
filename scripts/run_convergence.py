"""Grid-refinement study for the infinite square well.

Usage:  python scripts/run_convergence.py
Writes results/data/infinite_well_convergence.json and the convergence figures.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from quantum_mechanics.numerical.convergence import energy_convergence
from quantum_mechanics.systems import InfiniteSquareWell
from quantum_mechanics.visualization import (
    plot_cost,
    plot_error_vs_spacing,
    plot_spectrum_error_profile,
    save_both,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
DATA = ROOT / "results" / "data"

GRID_SIZES = [25, 50, 100, 200, 400, 800, 1600, 3200, 6400]
N_STATES = 5
LENGTH = 1.0


def main() -> None:
    well = InfiniteSquareWell(length=LENGTH)
    study = energy_convergence(well, GRID_SIZES, n_states=N_STATES)

    print(
        f"{'N':>6} {'h':>10} "
        + " ".join(f"{'err n=' + str(k + 1):>10}" for k in range(N_STATES))
        + "   time (s)"
    )
    for i, n in enumerate(study.n_points):
        errs = " ".join(f"{e:10.2e}" for e in study.errors[i])
        print(f"{n:6d} {study.spacings[i]:10.2e} {errs}   {study.solve_seconds[i]:.4f}")
    print("observed orders:", np.array2string(study.orders, precision=4))

    # error vs level at a fixed grid: prediction (n pi h / L)^2 / 12
    n_fixed, k_levels = 400, 40
    fixed = well.solve(n_fixed, n_states=k_levels)
    levels = np.arange(1, k_levels + 1)
    rel = well.relative_energy_errors(fixed)

    save_both(
        lambda t: plot_error_vs_spacing(study, t, spacing_scale=LENGTH),
        "infinite_well_convergence",
        FIGURES,
    )
    save_both(lambda t: plot_cost(study, t), "infinite_well_cost", FIGURES)
    save_both(
        lambda t: plot_spectrum_error_profile(levels, rel, fixed.grid.spacing / LENGTH, t),
        "infinite_well_error_vs_level",
        FIGURES,
    )

    # dense vs sparse timing on a modest grid (illustrates why the Hamiltonian is kept sparse)
    timing = {}
    import time

    for n in (200, 400, 800, 1600):
        row = {}
        for method in ("sparse", "dense"):
            t0 = time.perf_counter()
            well.solve(n, n_states=N_STATES, method=method)
            row[method] = time.perf_counter() - t0
        timing[str(n)] = row
        print(f"N={n:5d}  sparse {row['sparse']:.4f}s  dense {row['dense']:.4f}s")

    DATA.mkdir(parents=True, exist_ok=True)
    out = study.to_dict() | {"dense_vs_sparse_seconds": timing, "length": LENGTH}
    (DATA / "infinite_well_convergence.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
