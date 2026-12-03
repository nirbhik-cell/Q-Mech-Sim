# Results: time evolution

This report measures how the four time stepping methods behave: how fast their errors shrink, what they conserve, when they become unstable and how long a step takes.

Numbers come from `scripts/dynamics_study.py`, in dimensionless units ($\hbar=m=1$). Raw data is in `results/data/dynamics_study.json`. Four propagators (spectral, Crank-Nicolson, split operator, RK4) are compared against exact solutions that do not involve any of them.

## Free Gaussian packet

$x_0=-5$, $\sigma=1$, $k_0=2$ on $[-30,30]$, $N=1999$; split operator, $\Delta t=0.01$, to $t=8$.

![Free packet against the exact solution](../../results/figures/dynamics_free_packet.png)

- The width follows $\sigma\sqrt{1+(\hbar t/2m\sigma^2)^2}$ to a maximum relative error of $1.8\times10^{-3}$, and the centre reaches $10.989$ against $-5+2\cdot8=11$.
- That difference is spatial, not temporal. With the spectral propagator (no temporal error) the $L^2$ distance to the exact continuum solution at $t=4$ for $h=0.24,0.12,0.06,0.03$ is $0.2839,\ 0.0732,\ 0.0184,\ 0.00460$, with ratios $3.88,\ 3.98,\ 4.00$: second order in $h$.

## Order in the time step

Coherent state ($x_0=2$) in the oscillator, one period, $h=0.2$. The reference is the spectral propagator on the same grid, so each error is the time discretisation alone.

| $\Delta t=2\pi/n$, $n=$ | 128 | 256 | 512 | 1024 | 2048 | 4096 |
|---|---|---|---|---|---|---|
| Crank-Nicolson | $8.0\times10^{-2}$ | $2.0\times10^{-2}$ | $5.1\times10^{-3}$ | $1.3\times10^{-3}$ | $3.2\times10^{-4}$ | $8.0\times10^{-5}$ |
| split operator | $1.8\times10^{-3}$ | $4.5\times10^{-4}$ | $1.1\times10^{-4}$ | $2.8\times10^{-5}$ | $7.1\times10^{-6}$ | $1.8\times10^{-6}$ |
| RK4 | unstable | $5.6\times10^{-5}$ | $3.5\times10^{-6}$ | $2.2\times10^{-7}$ | $1.4\times10^{-8}$ | $8.6\times10^{-10}$ |

Fitted orders: **1.995**, **2.000** and **4.000**.

![Error against time step](../../results/figures/dynamics_temporal_order.png)

At equal step the Strang error is about 45 times smaller than Crank-Nicolson's for this problem although both are second order; the constants differ because the Crank-Nicolson phase error grows with the cube of the component energy. RK4 at $n=128$ ($\Delta t=0.049$) exceeds its stability limit $0.0309$ and is omitted from the fit.

## Conservation laws

Same problem on $h=0.1$, 20 periods ($t=125.7$), $\Delta t=2\pi/600$, 12,000 steps. This step is $0.89$ of the RK4 limit ($0.0117$).

| scheme | norm drift | energy drift |
|---|---|---|
| spectral | $4.8\times10^{-12}$ | $1.1\times10^{-11}$ |
| Crank-Nicolson | $6.7\times10^{-15}$ | $1.6\times10^{-13}$ |
| split operator | $4.1\times10^{-12}$ | $5.4\times10^{-5}$ |
| RK4 | $9.2\times10^{-7}$ | $5.6\times10^{-6}$ |

![Norm and energy over 20 periods](../../results/figures/dynamics_conservation.png)

- **Crank-Nicolson** conserves both to rounding, as the theory requires.
- **Split operator** conserves the norm but its energy oscillates at $5.4\times10^{-5}$. The amplitude over ten periods for $\Delta t=0.209,\ 0.105,\ 0.052,\ 0.026$ is $2.16\times10^{-2},\ 5.43\times10^{-3},\ 1.36\times10^{-3},\ 3.39\times10^{-4}$: a fitted slope of $1.998$, so $O(\Delta t^2)$, and bounded.
- **Spectral and split operator** drift in norm by about $3\times10^{-16}$ per step, linearly in the number of steps. This is rounding in the complex phase factors; it is $4\times10^{-12}$ after 12,000 steps and does not indicate a scheme error.
- **RK4** loses norm at every step ($9.2\times10^{-7}$ here, final norm $0.9999991$).

![Split-operator energy against time](../../results/figures/dynamics_split_energy.png)

## Stability

$h=0.2$ oscillator grid, 20 time units, step expressed in units of $\Delta t_{\max}=2\sqrt2\hbar/E_{\max}=0.0309$.

| $\Delta t/\Delta t_{\max}$ | 0.25 | 0.5 | 0.9 | 0.99 | 1.01 | 1.1 | $\ge1.25$ |
|---|---|---|---|---|---|---|---|
| RK4 final norm | 1.0000 | 1.0000 | 0.99998 | 0.99997 | $1.4\times10^{8}$ | $4\times10^{299}$ | overflow |
| Crank-Nicolson, split operator | 1 | 1 | 1 | 1 | 1 | 1 | 1 (to $10^{-13}$, up to $8\Delta t_{\max}$) |

![Stability](../../results/figures/dynamics_stability.png)

RK4's boundary sits where the theory puts it, between $0.99$ and $1.01$ of $\Delta t_{\max}$. The unitary schemes have no such limit; a large step costs them accuracy, not stability.

## Revival in the infinite well

$L=1$, $\psi_0$ a Gaussian with $x_0=0.5$, $\sigma=0.07$, $k_0=15$; spectral propagator, $N=1599$. $T_{\rm rev}=4mL^2/\pi\hbar=1.27324$.

![Quantum carpet and return probability](../../results/figures/dynamics_revival.png)

- Return probability at $T_{\rm rev}$: $0.999981$.
- Overlap of $\psi(T_{\rm rev}/2)$ with the mirror image $-\psi_0(L-x)$: $0.999995$.
- On the grid $E_n^{\rm disc}\ne n^2E_1$, so the revival is imperfect. The infidelity at $T_{\rm rev}$ for $h=0.01,\ 0.005,\ 0.0025,\ 0.00125,\ 0.000625$ is $0.390,\ 0.0638,\ 4.72\times10^{-3},\ 2.99\times10^{-4},\ 1.87\times10^{-5}$, with ratios $6.1,\ 13.5,\ 15.8,\ 16.0$: it falls as $h^4$ once the grid resolves the packet. At coarse grids the packet's higher harmonics dephase and the revival is lost.

## Driven oscillator (time-dependent Hamiltonian)

$V=\tfrac12x^2-F_0\cos(t)\,x$, $F_0=0.5$ (resonance), ground-state start, $t=12$, $h=0.094$. The classical orbit reaches $|x|=2.76$.

![Driven oscillator](../../results/figures/dynamics_driven.png)

- **Temporal order.** Against RK4 at $\Delta t=0.0025$ (below its limit $0.0087$) on the same grid, for $\Delta t=0.1,\ 0.05,\ 0.025,\ 0.0125$: Crank-Nicolson $0.505,\ 0.159,\ 0.0416,\ 0.0105$ (fitted slope 1.87, the first point is not asymptotic; the last two ratios are 3.97), split operator $7.7\times10^{-3},\ 1.9\times10^{-3},\ 4.8\times10^{-4},\ 1.2\times10^{-4}$ (slope 2.00).
- **Against the classical orbit.** $\max|\langle x\rangle-x_{\rm cl}|=0.041$ for split operator, $0.041$ for the RK4 reference and $0.049$ for Crank-Nicolson at $\Delta t=0.0125$. This is the spatial error of the grid, not the time step: with the split operator at $\Delta t=0.0125$ it is $0.156,\ 0.0410,\ 0.0103,\ 0.00251$ for $h=0.187,\ 0.093,\ 0.047,\ 0.023$, ratios $3.81,\ 3.98,\ 4.10$.

## Cost

Seconds per step, $h$ varied, oscillator potential, single run on one machine (indicative only).

| $N$ | 250 | 500 | 1000 | 2000 | 4000 |
|---|---|---|---|---|---|
| spectral | $4.2\times10^{-4}$ | $2.4\times10^{-3}$ | $8.6\times10^{-3}$ | $4.1\times10^{-2}$ | not run |
| Crank-Nicolson | $1.2\times10^{-5}$ | $2.1\times10^{-5}$ | $3.3\times10^{-5}$ | $5.4\times10^{-5}$ | $1.0\times10^{-4}$ |
| split operator | $7.0\times10^{-5}$ | $8.3\times10^{-5}$ | $7.2\times10^{-5}$ | $1.7\times10^{-4}$ | $7.9\times10^{-4}$ |
| RK4 | $4.1\times10^{-5}$ | $5.3\times10^{-5}$ | $7.2\times10^{-5}$ | $1.0\times10^{-4}$ | $1.7\times10^{-4}$ |

![Cost per step](../../results/figures/dynamics_cost.png)

The spectral step is quadratic in $N$; the others are close to linear.

## Known limitations

- Dirichlet walls only. A packet reaching a boundary reflects; there are no absorbing or transparent boundaries in the time-dependent code (the transparent boundaries of the tunnelling study are for stationary states).
- Fixed time steps; no adaptive control.
- The spectral propagator needs a static potential and is limited to $N\le6000$ by the dense solve. It is the reference, not a production method.
- The RK4 limit $\Delta t_{\max}$ is for the Hamiltonian at $t=0$; for a strongly time-dependent potential whose $E_{\max}$ grows it is not updated.
- Rounding drift in the spectral and split-operator norm is linear in the number of steps ($3\times10^{-16}$ per step); it would matter only for runs of order $10^{9}$ steps.
- The pre-asymptotic first point of the Crank-Nicolson driven-oscillator study ($\Delta t=0.1$) pulls the fitted order down to 1.87; the last two points give 1.99.
- Wavepacket scattering from a barrier is not repeated here (see [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator)); the link to the tunnelling study is only conceptual.

## References

- Nirbhik Gupta, *TDSE-simulator*, version 0.2.0 (2026), [source code](https://github.com/nirbhik-cell/TDSE-simulator) and [project page](https://nirbhik-cell.github.io/TDSE-simulator/).
