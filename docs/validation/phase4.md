# Phase 4 validation report: tunnelling and stationary scattering

This report checks the transmission calculations. Two independent methods are compared with each other, with textbook formulas and with the finite well energies from Phase 3.

Numbers come from `scripts/tunnelling_study.py` and the test suite, in dimensionless units ($\hbar=m=1$). Raw data is in `results/data/tunnelling_study.json`. Two independent solvers are used: a transfer matrix (exact for piecewise-constant potentials) and a finite-difference scattering solver with transparent boundaries. Closed forms and the finite-well bound states of Phase 3 serve as references.

## Square barrier

$V_0=2$, $a=1$.

![Square-barrier transmission, exact and grid solver](../../results/figures/tunnelling_spectrum.png)

- The transfer matrix agrees with the closed form to $10^{-15}$ over 600 energies from $0.04$ to $6$, on both sides of the barrier top.
- Exactly at $E=V_0$ the wavenumber vanishes; the floor $|k|\ge10^{-7}$ keeps the result within $2\times10^{-10}$ of the limit $[1+mV_0a^2/2\hbar^2]^{-1}=0.5$.
- The grid solver ($h=0.01$, 24 energies from $0.1$ to $6$) differs from the transfer matrix by at most $3.6\times10^{-5}$.
- $R+T-1$ is below $10^{-13}$ in every grid run, and the transfer matrix satisfies it to $10^{-11}$ for random multi-layer stacks, including different leads.
- Reciprocity holds: $T$ is the same for a structure and its mirror image to $10^{-12}$.
- $T=1$ to $10^{-12}$ at $qa=n\pi$, $n=1\dots4$; a zero-height barrier is fully transparent; a vanishing layer between leads at $0$ and $V_0$ reproduces the step formula $4k_1k_2/(k_1+k_2)^2$.

### A scattering state

At $E=0.98$ (the grid solver, $h=0.01$):

| | grid | exact |
|---|---|---|
| $T$ | 0.205497 | 0.205493 |
| $R$ | 0.794503 | |
| $R+T-1$ | $3\times10^{-14}$ | 0 |

![A scattering state](../../results/figures/tunnelling_state.png)

The density to the left of the barrier ranges over $[0.0118,\ 3.5772]$, equal to $[(1-\sqrt R)^2,\ (1+\sqrt R)^2]$ computed from the same run (test `test_density_left_of_the_barrier_oscillates_between_one_plus_and_minus_root_r_squared`). This checks the wavefunction, not only the coefficient.

### Convergence

Barrier edges on grid points at every refinement ($h=0.1\to0.00625$, three energies):

| $h$ | 0.1 | 0.05 | 0.025 | 0.0125 | 0.00625 |
|---|---|---|---|---|---|
| max $|T_{\rm grid}-T_{\rm exact}|$ | $3.67\times10^{-3}$ | $9.11\times10^{-4}$ | $2.27\times10^{-4}$ | $5.68\times10^{-5}$ | $1.42\times10^{-5}$ |
| ratio to previous | | 4.03 | 4.01 | 4.00 | 4.00 |

The fitted order is 2.003.

![Second-order convergence, square barrier](../../results/figures/tunnelling_convergence_square.png)

### Exponential dependence on width

For $V_0=5$, $E=1$ ($\kappa=2\sqrt2$), the slope of $\ln T$ against $a$ over $2\le a\le3.5$ is $-5.656851$ against $-2\kappa=-5.656854$.

![ln T against barrier width](../../results/figures/tunnelling_width.png)

## Smooth barrier

$V=V_0/\cosh^2x$, $V_0=5$. The closed-form transmission was checked against an independent 4000-layer staircase transfer matrix at six energies from $0.5$ to $7$ (agreement within $10^{-5}$, limited by the staircase), and the two branches ($s>1$ and $s<1$) are continuous at $s=1$.

| $E$ | exact | WKB | WKB / exact |
|---|---|---|---|
| 0.2 | $1.545\times10^{-7}$ | $1.250\times10^{-7}$ | 0.809 |
| 0.5 | $1.609\times10^{-6}$ | $1.258\times10^{-6}$ | 0.782 |
| 1.0 | $2.180\times10^{-5}$ | $1.698\times10^{-5}$ | 0.779 |
| 2.0 | $8.642\times10^{-4}$ | $6.736\times10^{-4}$ | 0.780 |
| 3.0 | $1.436\times10^{-2}$ | $1.135\times10^{-2}$ | 0.790 |

WKB follows the exponential energy dependence over five decades of $T$ but stays about 20% low, the missing prefactor.

The grid solver ($N=3200$ on $[-12,12]$) agrees with the exact formula to $4.1\times10^{-6}$ at twelve energies from $0.3$ to $6$. Over $N=200\dots3200$ the maximum error falls as $1.35\times10^{-4},\,3.43\times10^{-5},\,8.61\times10^{-6},\,2.16\times10^{-6},\,5.40\times10^{-7}$, a fitted order of 1.996.

![Smooth barrier](../../results/figures/tunnelling_smooth.png)

![Second-order convergence, smooth barrier](../../results/figures/tunnelling_convergence_smooth.png)

## Resonant tunnelling and the Phase 3 well

Two barriers of height $V_b=50$ around a well of width $2$ reproduce the geometry of the Phase 3 well ($a=1$, $V_0=50$). The finite-well bound states, measured from the well floor, are 1.0190, 4.0679, 9.1211, 16.1267, 24.9846, 35.4752 and 46.8404.

![Double-barrier transmission](../../results/figures/tunnelling_double_barrier.png)

Peaks for barrier thickness $b=0.5$:

| level | well level | $T$ peaks at | relative shift | peak $T$ | FWHM |
|---|---|---|---|---|---|
| 1 | 1.01895 | 1.01893 | $-1.7\times10^{-5}$ | 1.000000 | $9.7\times10^{-6}$ |
| 2 | 4.06793 | 4.06785 | $-2.0\times10^{-5}$ | 1.000000 | $1.1\times10^{-4}$ |
| 3 | 9.12113 | 9.12090 | $-2.5\times10^{-5}$ | 1.000000 | $5.4\times10^{-4}$ |
| 4 | 16.12670 | 16.12625 | $-2.8\times10^{-5}$ | 1.000000 | $2.4\times10^{-3}$ |
| 5 | 24.98461 | 24.98461 | $-1.3\times10^{-7}$ | 1.000000 | $1.1\times10^{-2}$ |
| 6 | 35.47518 | 35.48752 | $+3.5\times10^{-4}$ | 1.000000 | $5.4\times10^{-2}$ |

- **Peak value.** All six peaks reach $T=1$ for $b=0.3,\,0.4$ and $0.5$, as required for a symmetric structure (to $10^{-6}$ in the tests).
- **Positions.** Peaks lie within $3.5\times10^{-4}$ (relative) of the finite-well levels at $b=0.5$; at $b=0.3$ the largest shift is $+3.0\times10^{-3}$ (level 6) and $-9.3\times10^{-4}$ (levels 1 to 3).
- **Thickness dependence.** The level-1 offset shrinks by a factor of 7.24 from $b=0.4$ to $0.5$ and 7.22 from $0.5$ to $0.6$, against the prediction $e^{2\kappa\,\Delta b}=7.24$ with $\kappa=9.90$ (test `test_resonance_shift_decays_exponentially_with_barrier_thickness`, 5% tolerance).
- **Sign.** The shifts are negative for levels 1 to 5 and positive for level 6, changing sign near level 5. This is the observed behaviour; no explanation of the sign change is attempted here.

## Superlattice

![Superlattice minibands](../../results/figures/tunnelling_superlattice.png)

Barriers of height 20 and width 0.5, wells of width 1.5. For $N=2,3,4$ the second and third minibands each contain exactly $N-1$ peaks of height above 0.99 (test `test_superlattice_minibands_hold_n_minus_one_resonances`). Exploratory runs for $N$ up to 7 showed the same count in the third miniband.

## Physical checks

| check | result | test |
|---|---|---|
| transfer matrix against the rectangular-barrier closed form | $10^{-12}$ | `test_rectangular_barrier_matches_closed_form` |
| $E=V_0$ limit | $10^{-8}$ | `test_barrier_at_exactly_the_top` |
| $R+T=1$, random 6-layer stacks and unequal leads | $10^{-11}$ | `test_transmission_plus_reflection_is_one_for_a_random_stack`, `test_unitarity_with_different_leads` |
| reciprocity | $10^{-12}$ | `test_reciprocity_transmission_is_the_same_from_either_side` |
| single step with flux normalisation | $10^{-9}$ | `test_single_step_with_flux_normalisation` |
| above-barrier resonances $T=1$ | $10^{-12}$ | `test_above_barrier_resonances_have_unit_transmission` |
| thick-barrier slope $-2\kappa$ and prefactor | $10^{-4}$, $10^{-3}$ | `test_thick_barrier_asymptotics_and_exponential_width_dependence` |
| Pöschl–Teller formula against a 4000-layer staircase | $2\times10^{-5}$ | `test_poschl_teller_exact_formula_against_a_fine_staircase` |
| WKB within 0.7 to 0.9 of exact, ratio spread $<0.05$ | yes | `test_wkb_tracks_the_exponential_but_misses_the_prefactor` |
| double-barrier peaks on finite-well levels, $T_{\rm peak}=1$ | $10^{-3}$, $10^{-6}$ | `test_double_barrier_resonances_sit_on_the_finite_well_levels` |
| resonance shift $\propto e^{-2\kappa b}$ | 5% | `test_resonance_shift_decays_exponentially_with_barrier_thickness` |
| $N-1$ resonances per miniband | exact | `test_superlattice_minibands_hold_n_minus_one_resonances` |
| discrete dispersion $E=(1-\cos qh)/h^2$ | $10^{-12}$ | `test_discrete_wavenumber_satisfies_the_lattice_dispersion` |
| free particle: $T=1$, $R=0$ | $10^{-12}$ | `test_free_particle_is_perfectly_transmitted` |
| grid solver conserves probability | $10^{-11}$ | `test_grid_scattering_conserves_probability` |
| grid against transfer matrix, order 2 | ratios in $[3.7,4.3]$ | `test_grid_scattering_is_second_order_against_the_transfer_matrix` |
| grid against exact smooth barrier, order 2 | ratios in $[3.8,4.2]$ | `test_grid_scattering_is_second_order_against_the_exact_smooth_barrier` |
| grid against transfer matrix, double barrier | $2\times10^{-3}$ | `test_grid_and_transfer_matrix_agree_for_a_double_barrier` |
| input validation (lead heights, opaque stacks, band edge, non-vanishing ends) | raises | `test_energy_below_lead_is_rejected` and others |

## Known limitations

- The transfer matrix refuses stacks with $\kappa d>300$ (overflow of $e^{\kappa d}$); such stacks have $T<e^{-600}$. A scattering-matrix formulation would remove this limit and is not implemented.
- The grid solver requires the potential to vanish at both ends of the box and the energy to satisfy $mEh^2/\hbar^2<2$. It treats a single incident direction (from the left).
- The order of convergence for step potentials is clean only on grids that keep the edges on grid points. The error is bounded by $O(h^2)$ for arbitrary $N$ but its coefficient varies, as in Phase 3.
- Resonances of thick double barriers (for $b\ge1$ in the setup above) are narrower than the energy resolution used in the scans ($\sim10^{-7}$), so peak positions and widths were measured only for $b\le0.6$.
- The sign of the resonance shift is reported, not explained.
- The study is stationary. Wavepacket dynamics, energy spread and delay times are not covered here (see [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator) for the time-dependent picture).

## References

- Nirbhik Gupta, *TDSE-simulator*, version 0.2.0 (2026), [source code](https://github.com/nirbhik-cell/TDSE-simulator) and [project page](https://nirbhik-cell.github.io/TDSE-simulator/).
