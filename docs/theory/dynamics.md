# Time evolution and propagators

## Scope

Here we solve $i\hbar\,\partial_t\psi=H\psi$, the equation that says how a wavefunction changes in time. A computer cannot follow time continuously, so it takes many small steps of length $\Delta t$. There are several ways to take a step. This page explains four of them and what each one gets right or wrong.

The question is how the methods compare. For wave packets moving in one and two dimensions, see [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator).

## The exact step

For a time-independent $H$,

$$\psi(t+\Delta t)=e^{-iH\Delta t/\hbar}\,\psi(t),$$

This step is called unitary, which means it never changes the total probability $\|\psi\|^2=\sum_j|\psi_j|^2h$. The average energy $\langle H\rangle$ stays the same too. If $H$ itself changes with time, probability is still preserved but energy need not be. A good method stays close to the exact step and preserves as many of these quantities as it can.

## The four schemes

**Spectral.** Diagonalise the discrete $H$ once, $H\phi_n=E_n\phi_n$, and apply $\psi(t)=\sum_nc_ne^{-iE_nt/\hbar}\phi_n$. This is exact for the discrete Hamiltonian, so it has no temporal error and serves as the reference for the others. It needs a dense eigendecomposition ($O(N^2)$ per step) and a static potential.

**Crank-Nicolson.** The Cayley transform

$$\Big(1+\frac{i\Delta t}{2\hbar}H\Big)\psi_{n+1}=\Big(1-\frac{i\Delta t}{2\hbar}H\Big)\psi_n .$$

For Hermitian $H$ the operator $(1+i\tau H)^{-1}(1-i\tau H)$ is unitary, so the norm is conserved. It is also a function of $H$ alone, so it commutes with $H$ and $\langle H\rangle$ is conserved exactly. The local phase error of an eigencomponent is $\approx(E\Delta t/\hbar)^3/12$, so the scheme is second order, with an error constant that grows with the energy of the components present. The left-hand matrix is tridiagonal: one sparse LU factorisation, reused while $\Delta t$ and $V$ do not change, then $O(N)$ per step.

**Split operator (Strang).**

$$e^{-iH\Delta t/\hbar}\approx e^{-iV\Delta t/2\hbar}\,e^{-iT\Delta t/\hbar}\,e^{-iV\Delta t/2\hbar}.$$

Each factor is unitary. $V$ is diagonal in position space; $T$ is diagonal in the sine-transform basis (type-I DST, which diagonalises the Dirichlet Laplacian). With the finite-difference matrix the eigenvalues are

$$T_n=\frac{\hbar^2}{mh^2}\Big(1-\cos\frac{n\pi}{N+1}\Big),$$

so the scheme propagates *exactly the same* $H$ as every other propagator here, and its distance from the spectral one is purely the splitting error. The error is second order with a constant set by the nested commutators $[T,[T,V]]$ and $[V,[V,T]]$. The scheme does not conserve $\langle H\rangle$: it conserves a nearby "shadow Hamiltonian" $\tilde H=H+O(\Delta t^2)$, so $\langle H\rangle$ oscillates at $O(\Delta t^2)$ without a secular drift. The option `kinetic="spectral"` uses the continuum $\hbar^2k_n^2/2m$ instead.

**RK4.** Classical fourth-order Runge-Kutta on $\dot\psi=-iH\psi/\hbar$. Its amplification factor on the imaginary axis is $R(iy)=1+iy-y^2/2-iy^3/6+y^4/24$, with

$$|R(iy)|^2=1-\frac{y^6}{72}+\frac{y^8}{576}.$$

It is therefore slightly dissipative for small $y$ (the norm decays at order $\Delta t^6$ per step), and $|R|>1$ for $y>2\sqrt2$. With $y=E_{\max}\Delta t/\hbar$ the scheme is stable only for $\Delta t<2\sqrt2\,\hbar/E_{\max}$. On a grid $E_{\max}\sim 2\hbar^2/mh^2$, so the limit shrinks as $h^2$. RK4 is included as the contrast.

## Time-dependent potentials

For $V(x,t)$, Crank-Nicolson and the split-operator scheme evaluate the potential at the midpoint $t+\Delta t/2$, which keeps both second order. RK4 evaluates it at the stage times. The spectral propagator does not support it.

## Exact references

None of these use the grid.

- **Free Gaussian packet.** With $\tau=1+i\hbar t/2m\sigma^2$ the packet $\psi_0=(2\pi\sigma^2)^{-1/4}e^{-(x-x_0)^2/4\sigma^2+ik_0(x-x_0)}$ evolves into
$$\psi(x,t)=(2\pi\sigma^2)^{-1/4}\tau^{-1/2}\exp\Big[-\frac{(x-x_0-vt)^2}{4\sigma^2\tau}+ik_0(x-x_0)-\frac{i\hbar k_0^2t}{2m}\Big],\quad v=\frac{\hbar k_0}{m},$$
with width $\Delta x(t)=\sigma\sqrt{1+(\hbar t/2m\sigma^2)^2}$.
- **Coherent state.** A Gaussian of width $\ell=\sqrt{\hbar/m\omega}$ displaced to $(x_c,p_c)$ in an oscillator keeps its shape and moves on the classical orbit, returning after $2\pi/\omega$.
- **Revival in the infinite well.** $E_n=n^2E_1$, so every phase $e^{-in^2E_1t/\hbar}$ equals 1 at $T_{\rm rev}=4mL^2/\pi\hbar$ and $\psi(t+T_{\rm rev})=\psi(t)$ for any state. At $T_{\rm rev}/2$ the phases are $(-1)^n$ and, since $\sin\frac{n\pi(L-x)}{L}=(-1)^{n+1}\sin\frac{n\pi x}{L}$, the state is the mirror image $-\psi_0(L-x)$.
- **Driven oscillator.** For $V=\tfrac12m\omega^2x^2-F(t)x$, Ehrenfest's theorem is exact because the force is linear in $x$: $\langle x\rangle$ and $\langle p\rangle$ follow the classical equations $\dot x=p/m$, $\dot p=-m\omega^2x+F(t)$, and a coherent state stays coherent. At resonance, $F=F_0\cos\omega t$ from rest gives $x(t)=\frac{F_0}{2m\omega}\,t\sin\omega t$.

## Two sources of error

The computed answer differs from the true one for two separate reasons: the grid has a finite spacing $h$, and time moves in finite steps $\Delta t$. A comparison with a continuum result mixes a spatial error ($O(h^2)$, from the finite-difference dispersion $E_n^{\rm disc}\neq E_n$) and a temporal one. The study separates them:

- temporal order is measured against the **spectral propagator on the same grid** (exact for the discrete $H$), or, for a time-dependent $H$, against RK4 at a step far below its limit;
- spatial order is measured with the temporal error removed (spectral propagator, or a small step).

## Limitations of the model

Dirichlet walls (a packet that reaches the boundary reflects); fixed time steps; no absorbing boundaries; one dimension; the spectral propagator needs a static potential and a dense solve ($N\le6000$ here).

![Free packet](../../results/figures/dynamics_free_packet.png)

## References

- Nirbhik Gupta, *TDSE-simulator*, version 0.2.0 (2026), [source code](https://github.com/nirbhik-cell/TDSE-simulator) and [project page](https://nirbhik-cell.github.io/TDSE-simulator/).
