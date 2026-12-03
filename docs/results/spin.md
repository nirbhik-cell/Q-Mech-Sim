# Results: spin 1/2

This report checks the spin calculations. Spin has only two states, so exact answers exist for every calculation.

Numbers come from `scripts/spin_study.py`. Raw data is in `results/data/spin_study.json`. Units are $\hbar=1$ unless stated. The state space is two-dimensional, so exact references exist for every check.

## Pauli algebra

For all nine pairs $(i,j)$ the residuals of $\sigma_i\sigma_j=\delta_{ij}+i\epsilon_{ijk}\sigma_k$, of the commutator $2i\epsilon_{ijk}\sigma_k$ and of the anticommutator $2\delta_{ij}$ are $0$ (exact in floating point, since all entries are $0,\pm1,\pm i$). In SI units $[S_x,S_y]=i\hbar S_z$ and $S^2=\tfrac34\hbar^2$ hold to rounding.

## States on the Bloch sphere

- The Bloch vector of 20 random states has length 1 to $10^{-14}$, and $(\theta,\phi)\to$ state $\to$ Bloch vector round-trips.
- `eigenstate(n, ±1)` satisfies $(\hat n\cdot\sigma)\psi=\pm\psi$ to $10^{-14}$ for random directions, and its Bloch vector is $\pm\hat n$.
- A global phase leaves the Bloch vector unchanged.

## Measurement

![Stern-Gerlach frequencies against cos²(α/2)](../../results/figures/spin_stern_gerlach.png)

- $P(+)=\cos^2(\alpha/2)$ for spin up prepared along $z$ and measured along an axis at angle $\alpha$ (exact in `transition_probability`).
- Seeded simulation, 4000 shots at each of 13 angles: the largest deviation from $\cos^2(\alpha/2)$ is $1.83$ standard errors (binomial), with no angle beyond 2.
- Sequence $z{+}\to x{+}\to z$: $P(z-)=0.49965$ over 20,000 runs against the exact $0.5$.
- Uncertainty, over an $11\times13$ grid of Bloch angles: $\Delta S_x\Delta S_y-\tfrac\hbar2|\langle S_z\rangle|\ge-6\times10^{-17}$ (so it holds, equality at the $z$ and $x$ eigenstates), and $\Delta S_x^2+\Delta S_y^2+\Delta S_z^2=\tfrac12\hbar^2$ to $2\times10^{-16}$.

## Rotations and spinors

![Spinor rotation](../../results/figures/spin_spinor_rotation.png)

- $U(2\pi)=-1$ to $9\times10^{-17}$ and $U(4\pi)=+1$ to $2\times10^{-16}$, for three different axes.
- Rotating $(|{\uparrow}\rangle+|{\downarrow}\rangle)/\sqrt2$ about $z$ by $2\pi$: the amplitude is $-1$ (times the starting value), the Bloch vector is back at $(1,0,0)$ to $2\times10^{-16}$ and the overlap with the start is $1$. The sign is invisible in probability, as it must be.
- $U(\alpha)$ equals `scipy.linalg.expm` of $-i\alpha\,\hat n\cdot\sigma/2$ to $10^{-14}$ for random axes and angles.

## Larmor precession

![Larmor precession against the exact rotation](../../results/figures/spin_larmor_components.png)

$\boldsymbol\omega=(0.6,0,0.8)$, $|\omega|=1$, two periods, 600 steps.

| initial state | max deviation of Bloch vector from $\mathbf s(t)$ | norm error |
|---|---|---|
| along $+x$ | $1.7\times10^{-15}$ | $6.0\times10^{-15}$ |
| $72^\circ$ from $z$ | $5.3\times10^{-15}$ | $5.8\times10^{-15}$ |

The exact $\mathbf s(t)$ is the Rodrigues rotation.

**Electron in 1 T (SI).** $\gamma_e=1.76085963023\times10^{11}$ rad s$^{-1}$ T$^{-1}$ (computed from $g_ee/2m_e$ and computed with CODATA 2018 constants), Larmor frequency $28.0250$ GHz, period $35.682$ ps, level splitting $\hbar\omega=115.90\ \mu$eV. After one period the Bloch vector returns to $8\times10^{-16}$ and a quarter period turns $x$ into $y$.

## Rabi oscillations

![Rabi oscillations](../../results/figures/spin_rabi.png)

$\omega_0=2$, $\omega_1=0.3$, 4000 steps to $t=40$, Magnus integrator in the (time-dependent) lab frame, against $\frac{\omega_1^2}{\Omega^2}\sin^2\frac{\Omega t}{2}$:

- detunings $\Delta/\omega_1=0,\ 0.5,\ 1,\ 2$: maximum $|P_{\rm num}-P_{\rm exact}|=1.8\times10^{-9}$ over all four;
- a $\pi$ pulse on resonance leaves $P_\downarrow=1.000000000000$ and the Bloch vector at $(0,0,-1)$ to $10^{-6}$ (the Bloch components carry the square root of the probability error);
- the exact rotating-frame state satisfies $i\dot\psi=H(t)\psi$ to $10^{-8}$ (finite-difference check).

![Resonance line shape](../../results/figures/spin_rabi_lineshape.png)

Flip probability after a pulse of length $\pi/\omega_1$ for 25 detunings in $[-3\omega_1,3\omega_1]$: the maximum deviation from the formula is $1.3\times10^{-8}$.

## Order of the integrators

Rotating-field problem, $\omega_0=2$, $\omega_1=0.3$, drive $1.8$, to $t=20$, error in the final state:

| steps | 50 | 100 | 200 | 400 | 800 |
|---|---|---|---|---|---|
| midpoint | $4.4\times10^{-2}$ | $1.11\times10^{-2}$ | $2.77\times10^{-3}$ | $6.9\times10^{-4}$ | $1.73\times10^{-4}$ |
| Magnus 4 | $1.05\times10^{-3}$ | $6.6\times10^{-5}$ | $4.1\times10^{-6}$ | $2.6\times10^{-7}$ | $1.6\times10^{-8}$ |

Fitted orders $1.997$ and $3.997$. The norm error is below $2.4\times10^{-14}$ for both.

![Order of the integrators](../../results/figures/spin_convergence.png)

## Known limitations

- One spin, with a prescribed classical field. No relaxation, dephasing, noise or multi-spin coupling (the density matrix study treats open systems).
- The Monte-Carlo measurement check is statistical and seeded: a different seed gives different, equally valid, numbers. It shows agreement within binomial error, not exact equality.
- The error floor for Larmor precession is rounding ($10^{-15}$), so those checks verify implementation, not an approximation; the integrator order is measured only for the time-dependent case.
- The Rabi results are for the rotating-wave-free (exact) rotating field, which contains no counter-rotating term. A linearly polarised drive would add a Bloch-Siegert shift that this study does not cover.
