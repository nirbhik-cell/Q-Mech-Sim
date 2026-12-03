# Results: finite square well

This report compares two independent ways of finding the bound states of the finite well: solving the matching conditions, and diagonalising the matrix. It also records how the sudden step in the potential affects accuracy.

Numbers come from `scripts/finite_well_study.py`, in dimensionless units ($\hbar=m=1$) with $a=1$, $V_0=50$. That gives $z_0=a\sqrt{2mV_0}/\hbar=10$ and $\lceil 2z_0/\pi\rceil=7$ bound states. Grid: default box $\pm5.77a$ (set by the weakest state), $N=3200$ interior points, $h=0.0036$. Raw data is in `results/data/finite_well_study.json`.

## Exact solution

The seven roots of the matching conditions are found by Brent's method; each satisfies $z\tan z=\sqrt{z_0^2-z^2}$ (even) or $-z\cot z=\sqrt{z_0^2-z^2}$ (odd) and lies in its predicted interval $((n-1)\pi/2,\,n\pi/2)$.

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

With arbitrary $N$ the coefficient of $h^2$ depends on where the edge falls inside its cell. For the ground state it is $0.0434$ on aligned grids and ranges over $[-0.050,\,+0.0435]$ across 30 values of $N$ from 600 to 4000. A slope fitted to four arbitrary refinements $N=1600\dots12800$ gave 1.78, 1.47 and 1.98 for the first three levels, while the aligned fit gives 1.99 to 2.00. The sudden jump in the potential causes this.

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

## Known limitations

- The default box is sized from the weakest bound state and clipped to $[3a,40a]$. A state extremely close to threshold (for instance $z_0$ just above a multiple of $\pi/2$) does not fit inside it. At $z_0=\pi/2+0.02$ the computed second level is wrong by 50%, and at $z_0=\pi+0.01$ the third by 39% ($N=4000$, default box). `solve` warns in this case; pass a larger `box_half_width` and enough points to keep $h$ small.
- The convergence order is only clean when the edge's position in a grid cell is held fixed. With arbitrary $N$ the fitted slope is unreliable even though the error remains $O(h^2)$.
- The error is largest for states near the threshold, where the decay length is longest; the seventh state is off by $10^{-3}$ at $h=0.0036$.
- Only bound states exist on a Dirichlet box. Continuum states are treated in the tunnelling study.
- The study covers one depth ($z_0=10$) in detail. Other depths are covered by the analytic checks and the limits above, not by a convergence study.
