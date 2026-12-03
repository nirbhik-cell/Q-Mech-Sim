# Tunnelling and stationary scattering

## Scope

A particle with one definite energy $E$ travels toward a barrier. Some of it is reflected and some gets through. We call the fraction that gets through $T$ and the fraction reflected $R$. The aim is to find both for any energy.

Nothing here moves in time. The solutions are steady waves, like a steady beam of particles. The companion project [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator) shows the other view, a single wave packet moving through a barrier. The two views agree when the packet contains a narrow range of energies.

## Scattering states

For a particle incident from the left on a potential that vanishes far away,

$$\psi(x)=\begin{cases}e^{ikx}+r\,e^{-ikx} & x\to-\infty\\ t\,e^{ikx} & x\to+\infty\end{cases},\qquad k=\frac{\sqrt{2mE}}{\hbar},$$

Here $e^{ikx}$ is the incoming wave, $r$ the size of the reflected wave and $t$ the size of the transmitted wave. Counting how much probability flows in and out gives

$$T=|t|^2,\qquad R=|r|^2,\qquad R+T=1.$$

If the two leads have different potentials the factor $k_R/k_L$ multiplies $|t|^2$ (flux, not amplitude, is conserved).

## Rectangular barrier

For $V=V_0$ on $0<x<a$ and $\kappa=\sqrt{2m(V_0-E)}/\hbar$, matching $\psi$ and $\psi'$ at both edges gives

$$T=\left[1+\frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\right]^{-1}\quad(E<V_0),\qquad
T=\left[1+\frac{V_0^2\sin^2 qa}{4E(E-V_0)}\right]^{-1}\quad(E>V_0),$$

with $q=\sqrt{2m(E-V_0)}/\hbar$. At $E=V_0$ the limit is $[1+mV_0a^2/2\hbar^2]^{-1}$.

**Thick barrier.** For $\kappa a\gg1$, $T\approx\dfrac{16E(V_0-E)}{V_0^2}e^{-2\kappa a}$, so $\ln T$ falls in a straight line as the barrier gets wider, with slope $-2\kappa$. A small change in width therefore changes the transmission enormously. This is the signature of tunnelling.

![Tunnelling probability against barrier width](../../results/figures/tunnelling_width.png)

**Above the barrier.** For $E>V_0$ the particle has enough energy but the potential steps still reflect part of the wave. $T=1$ exactly when $qa=n\pi$, because the waves reflected from the two edges cancel each other. The same effect makes thin films look coloured, and in optics it is called the Fabry-Pérot condition.

![Square-barrier transmission](../../results/figures/tunnelling_spectrum.png)

**The wavefunction.** To the left of the barrier the incident and reflected waves interfere, so $|\psi|^2$ oscillates between $(1-\sqrt R)^2$ and $(1+\sqrt R)^2$. Inside the barrier it decays, and on the right it is constant and equal to $T$.

![A scattering state](../../results/figures/tunnelling_state.png)

## Transfer matrices

This method handles any potential made of flat steps. In each flat region the wave is a mix of a right moving and a left moving part. A small $2\times2$ matrix connects the mix in one region to the mix in the next, and multiplying the matrices together connects one end to the other.

For a stack of layers of constant potential, write $\psi=A_je^{ikx}+B_je^{-ikx}$ in each region with $k_j=\sqrt{2m(E-V_j)}/\hbar$, imaginary where $E<V_j$. Continuity of $\psi$ and $\psi'$ at an interface from medium $j$ to $j+1$ is

$$\begin{pmatrix}A\\B\end{pmatrix}_j=D_j^{-1}D_{j+1}\begin{pmatrix}A\\B\end{pmatrix}_{j+1},\qquad D(k)=\begin{pmatrix}1&1\\ ik&-ik\end{pmatrix},$$

and crossing a layer of width $d$ multiplies by $\mathrm{diag}(e^{-ikd},e^{ikd})$. Chaining these gives one matrix $M$ with $(1,r)^T=M(t,0)^T$, hence $t=1/M_{11}$ and $r=M_{21}/M_{11}$. Unitarity $R+T=1$ is therefore a check on the arithmetic, not an assumption. The transfer matrix is exact for any piecewise-constant potential, so a fine staircase approximates a smooth barrier.

Two numerical notes. At $E=V_j$ the wavenumber vanishes and $1/k$ diverges, so $|k|<10^{-7}$ is replaced by $10^{-7}$ (an energy shift of about $10^{-14}$). And $e^{\kappa d}$ overflows for very opaque layers, so a stack with $\kappa d>300$ raises an error instead of returning a wrong number.

## Resonant tunnelling

Place two identical barriers a short distance apart. The gap between them acts like a well. At certain energies, close to the levels the gap would hold, the particle passes almost freely, even though either barrier alone would send it back:

![Double-barrier transmission](../../results/figures/tunnelling_double_barrier.png)

Three facts, each checked in the validation report:

- **Peak value.** For a symmetric structure the transmission at resonance is exactly 1.
- **Peak positions.** When the barriers are thick the peaks lie on the bound states of the *finite well* of Phase 3 with the same width and depth (measured from the well floor). The offset decays as $e^{-2\kappa b}$ with barrier thickness $b$ and the bound state's decay constant $\kappa$.
- **Widths.** The peaks narrow quickly as the barriers thicken: the lowest level has FWHM $5.5\times10^{-4}$ at $b=0.3$ and $9.7\times10^{-6}$ at $b=0.5$.

## Superlattices

With $N$ equal barriers there are $N-1$ gaps, and neighbouring gaps affect each other. Each single level splits into $N-1$ closely spaced peaks. A group of such peaks is called a miniband, and it is the first step toward the energy bands of a crystal. Every miniband in the figure holds $N-1$ unit-height peaks.

![Superlattice minibands](../../results/figures/tunnelling_superlattice.png)

## Smooth barriers

The transfer matrix handles a smooth potential only as a staircase. Two other routes are used here.

**Exact.** For $V=V_0/\cosh^2\alpha x$ (Landau and Lifshitz), with $s=8mV_0/\hbar^2\alpha^2$ and $k=\sqrt{2mE}/\hbar$,

$$T=\frac{\sinh^2(\pi k/\alpha)}{\sinh^2(\pi k/\alpha)+\cosh^2\big(\tfrac\pi2\sqrt{s-1}\big)}\quad(s>1),$$

with $\cosh$ replaced by $\cos$ and $\sqrt{s-1}$ by $\sqrt{1-s}$ for $s<1$. It is verified in the tests against an independent 4000-layer staircase.

**WKB.** For a thick, smooth barrier, $T\approx\exp\left(-2\int\kappa\,dx\right)$ over the region where $V>E$. It has no prefactor, so it tracks the energy dependence but is systematically off:

![Smooth barrier: exact, grid solver and WKB](../../results/figures/tunnelling_smooth.png)

## Scattering on a grid

For a potential with no closed form, solve $(H-E)\psi=0$ on a grid with an incident wave and outgoing waves at both ends. On the lattice the plane wave $e^{iqx_j}$ satisfies the discrete equation with

$$E=\frac{\hbar^2}{mh^2}(1-\cos qh)\ne\frac{\hbar^2q^2}{2m},$$

so the boundary conditions use the **discrete** $q$. Setting $\psi_{N+1}=e^{iqh}\psi_N$ on the right, and the same for the scattered part $\psi-\psi_{\rm inc}$ on the left, makes the boundaries transparent to rounding error: a free particle has $T=1$ and $R=0$ exactly. The system is complex tridiagonal and is solved directly. The discrete current is conserved, so $R+T=1$ to $10^{-14}$.

The energy must lie in the band of the difference operator, $mEh^2/\hbar^2<2$, and the potential must vanish at the ends of the box so that both leads are free; both are checked.

Step potentials are cell-averaged as in Phase 3, so the error is $O(h^2)$ for any alignment of the edges. The order is measured on grids whose barrier edges sit on grid points.

![Second-order convergence for a square barrier](../../results/figures/tunnelling_convergence_square.png)

![Second-order convergence for a smooth barrier](../../results/figures/tunnelling_convergence_smooth.png)

## References

- Nirbhik Gupta, *TDSE-simulator*, version 0.2.0 (2026), [source code](https://github.com/nirbhik-cell/TDSE-simulator) and [project page](https://nirbhik-cell.github.io/TDSE-simulator/).
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018), chapter 2.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics (Non-relativistic Theory)*, 3rd ed., Pergamon (1977), the section on transmission through a barrier.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer (1994), chapter 5.
