# Phase 3 validation report: finite square well

This report compares two independent ways of finding the bound states of the finite well: solving the matching conditions, and diagonalising the matrix. It also records how the sudden step in the potential affects accuracy.

Numbers come from `scripts/finite_well_study.py` and the test suite, in dimensionless units ($\hbar=m=1$) with $a=1$, $V_0=50$. That gives $z_0=a\sqrt{2mV_0}/\hbar=10$ and $\lceil 2z_0/\pi\rceil=7$ bound states. Grid: default box $\pm5.77a$ (set by the weakest state), $N=3200$ interior points, $h=0.0036$. Raw data is in `results/data/finite_well_study.json`.

## Exact solution

The seven roots of the matching conditions are found by Brent's method; each satisfies $z\tan z=\sqrt{z_0^2-z^2}$ (even) or $-z\cot z=\sqrt{z_0^2-z^2}$ (odd) to a relative $10^{-9}$ in the tests, and lies in its predicted interval $((n-1)\pi/2,\,n\pi/2)$.

| $n$ | parity | $E_n$ exact | $E_n/V_0$ | $1/\kappa_n$ $(a)$ | $P_{\rm outside}$ |
|---|---|---|---|---|---|
| 1 | even | −48.98105 | −0.97962 | 0.1010 | 0.00187 |
| 2 | odd | −45.93207 | −0.91864 | 0.1043 | 0.00769 |
| 3 | even | −40.87887 | −0.81758 | 0.1106 | 0.01817 |
| 4 | odd | −33.87330 | −0.67747 | 0.1215 | 0.03494 |
| 5 | even | −25.01539 | −0.50031 | 0.1414 | 0.06189 |
| 6 | odd | −14.52482 | −0.29050 | 0.1855 | 0.11104 |
| 7 | even | −3.15960 | −0.06319 | 0.3978 | 0.26661 |

![Graphical solution](../../results/figures/finite_well_graphical.png)

The analytic wavefunctions integrate to 1 within $10^{-11}$ on a fine grid, are continuous with continuous derivative at $x=\pm a$, have definite parity and $n-1$ nodes.

![Potential, levels and wavefunctions](../../results/figures/finite_well_levels.png)

![Numerical against exact eigenfunctions](../../results/figures/finite_well_eigenfunctions.png)

## Numerical energies

| $n$ | numerical | exact | relative error |
|---|---|---|---|
| 1 | −48.98104 | −48.98105 | $1.4\times10^{-7}$ |
| 2 | −45.93207 | −45.93207 | $5.4\times10^{-8}$ |
| 3 | −40.87896 | −40.87887 | $2.2\times10^{-6}$ |
| 4 | −33.87368 | −33.87330 | $1.1\times10^{-5}$ |
| 5 | −25.01642 | −25.01539 | $4.1\times10^{-5}$ |
| 6 | −14.52695 | −14.52482 | $1.5\times10^{-4}$ |
| 7 | −3.16292 | −3.15960 | $1.1\times10^{-3}$ |

The error grows toward the threshold. It is not monotonic in $n$ at the lowest levels: the first two are small partly because of where the edge happens to fall in a grid cell at this $N$ (see below). The largest eigenfunction error (in units of $a^{-1/2}$) is $1.3\times10^{-5}$ for $n=1$ rising to $1.6\times10^{-4}$ for $n=7$.

![Numerical against exact energies](../../results/figures/finite_well_energy_comparison.png)

## Convergence and the step potential

The potential is a step, so it enters $H$ as a cell average. With the edge on a grid point at every refinement (box $6a$, $N+1=12m$, $m=25\dots800$) the observed orders are clean:

| level | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| observed order | 1.993 | 1.992 | 1.984 | 2.013 | 2.001 |

![Error against grid spacing](../../results/figures/finite_well_convergence.png)

With arbitrary $N$ the error is still bounded by $(h/a)^2$ (test `test_error_is_bounded_by_h_squared_for_any_edge_alignment`, $N=1600,3200,6400$), but the coefficient of $h^2$ depends on where the edge falls inside its cell. For the ground state it is $0.0434$ on aligned grids and ranges over $[-0.050,\,+0.0435]$ across 30 values of $N$ from 600 to 4000. A slope fitted to four arbitrary refinements $N=1600\dots12800$ gave 1.78, 1.47 and 1.98 for the first three levels, while the aligned fit gives 1.99 to 2.00. The sudden jump in the potential causes this.

![Alignment dependence](../../results/figures/finite_well_alignment.png)

## Penetration

![Exponential tails and forbidden-region probability](../../results/figures/finite_well_penetration.png)

The numerical $|\psi|^2$ follows the exact exponential tails over ten orders of magnitude. The probability outside the well rises from 0.19% (ground state) to 26.7% (seventh state), which lies $0.063V_0$ below threshold.

## Limits

**Deep well.** The ratio $(E_1+V_0)/E_1^\infty$ against $z_0$:

| $z_0$ | 3 | 10 | 30 | 100 | 400 |
|---|---|---|---|---|---|
| exact ratio | 0.5549 | 0.8259 | 0.9365 | 0.9803 | 0.9950 |
| $1-2/z_0$ | 0.333 | 0.800 | 0.933 | 0.980 | 0.995 |

The ratio approaches 1 from below and agrees with the leading asymptote $1-2/z_0$ to better than $10^{-3}$ for $z_0\ge100$.

![Approach to the infinite well](../../results/figures/finite_well_infinite_limit.png)

**Weak well.** At $z_0=0.05$ the exact ground-state energy is 0.9967 of the delta-potential value $-2ma^2V_0^2/\hbar^2$.

## Physical checks

| check | result | test |
|---|---|---|
| matching conditions at every root | $10^{-9}$ relative | `test_roots_satisfy_matching_conditions` |
| root in the $n$th half-$\pi$ interval | yes | `test_root_k_lies_in_the_k_th_half_pi_interval` |
| bound-state count $\lceil2z_0/\pi\rceil$ at $z_0=0.05,1.5,1.6,4.7,4.8$ | 1, 1, 2, 3, 4 | `test_bound_state_count_jumps_at_multiples_of_half_pi` |
| at least one state for a very weak well | yes | `test_at_least_one_bound_state_however_weak` |
| analytic states normalised | $<10^{-9}$ | `test_wavefunctions_are_normalised` |
| parity and node count | exact | `test_wavefunctions_have_definite_parity_and_correct_nodes` |
| $\psi$, $\psi'$ continuous at $\pm a$ | $10^{-5}$, $10^{-3}$ | `test_psi_and_derivative_continuous_at_the_edges` |
| Hellmann–Feynman $dE_n/dV_0=-P_{\rm in}$, all 7 states | $10^{-6}$ | `test_hellmann_feynman_links_energy_slope_to_probability_inside` |
| deep-well limit, $1-2/z_0$ | $10^{-3}$ at $z_0=100$ | `test_infinite_well_limit` |
| weak-well delta-function limit | 2% | `test_weak_well_limit_is_the_delta_function_binding_energy` |
| numerical energies against exact | $<10^{-3}$ (first six) | `test_numerical_energies_match_exact` |
| numerical $P_{\rm outside}$ against closed form | $2\times10^{-3}$ | `test_numerical_probability_outside_matches_closed_form` |
| cell average conserves $\int V\,dx$ | $10^{-12}$ | `test_cell_average_preserves_depth_and_edges` |
| orthonormality of numerical states | $<10^{-10}$ | `test_numerical_states_resemble_exact_and_are_orthonormal` |
| SI: electron, $a=0.5$ nm, $V_0=10$ eV | $z_0=8.10$, six states, $E_1+V_0=0.2976$ eV (infinite 1 nm well: 0.376 eV), numerical error $<10^{-3}$ | `test_si_units_electron_in_a_ten_electronvolt_well` |

## Known limitations

- The default box is sized from the weakest bound state and clipped to $[3a,40a]$. A state extremely close to threshold (for instance $z_0$ just above a multiple of $\pi/2$) would be perturbed by the wall, and the code does not warn about it.
- The convergence order is only clean when the edge's position in a grid cell is held fixed. With arbitrary $N$ the fitted slope is unreliable even though the error remains $O(h^2)$.
- The error is largest for states near the threshold, where the decay length is longest; the seventh state is off by $10^{-3}$ at $h=0.0036$.
- Only bound states exist on a Dirichlet box. Continuum states are the subject of Phase 4.
- The study covers one depth ($z_0=10$) in detail. Other depths are covered by the analytic checks and the limits above, not by a convergence study.
