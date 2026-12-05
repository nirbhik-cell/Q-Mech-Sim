# The finite square well

## Problem

A particle of mass $m$ moves in a well of width $2a$ and depth $V_0$:

$$V(x)=\begin{cases}-V_0 & |x|<a\\ 0 & |x|>a\end{cases}$$

The particle is bound, meaning it stays near the well, when its energy lies between $-V_0$ and $0$. Unlike in the infinite well, the walls have a finite height. The wavefunction does not stop at them. It continues a short way outside, getting smaller the farther it goes.

## Exact solution

Define

$$k=\frac{\sqrt{2m(E+V_0)}}{\hbar},\qquad \kappa=\frac{\sqrt{-2mE}}{\hbar},\qquad z=ka,\qquad z_0=\frac a\hbar\sqrt{2mV_0}.$$

Here $k$ describes how fast the wave oscillates inside the well, $\kappa$ how fast it dies away outside, and $z_0$ measures how strong the well is. They are linked by $(ka)^2+(\kappa a)^2=z_0^2$. Because the well is symmetric, every state is either even (the same on both sides) or odd (the sign flips). This property is called parity.

**Even states.** $\psi=A\cos kx$ inside and $\psi=A\cos(ka)\,e^{-\kappa(|x|-a)}$ outside.

**Odd states.** $\psi=A\sin kx$ inside and $\psi=\operatorname{sgn}(x)\,A\sin(ka)\,e^{-\kappa(|x|-a)}$ outside.

The wave and its slope must join smoothly at the wall, $x=a$. Requiring this gives the matching conditions

$$\text{even: } z\tan z=\sqrt{z_0^2-z^2},\qquad \text{odd: } -z\cot z=\sqrt{z_0^2-z^2}.$$

All the energies depend on the single number $z_0$. These equations have no solution that can be written as a formula, but they are easy to picture. Plot the quarter circle $\sqrt{z_0^2-z^2}$ together with $z\tan z$ and $-z\cot z$. Each point where the curves cross is one allowed state.

![Graphical solution for z0 = 10](../../results/figures/finite_well_graphical.png)

### Counting the states

The $n$th root lies in $((n-1)\pi/2,\ n\pi/2)$, with even $n$ odd-parity and odd $n$ even-parity. A new level therefore enters from $E=0$ each time $z_0$ passes a multiple of $\pi/2$, and

$$N_{\rm bound}=\left\lceil \frac{2z_0}{\pi}\right\rceil .$$

There is always at least one (even) state, however shallow the well.

![Levels against well depth](../../results/figures/finite_well_depth.png)

### Solving the conditions

The code writes the conditions in the pole-free forms $z\sin z-w\cos z=0$ (even) and $z\cos z+w\sin z=0$ (odd) with $w=\sqrt{z_0^2-z^2}$, so no tangent ever diverges. Each family has exactly one sign change on the interval named above (clipped at $z_0$), and Brent's method finds it to $10^{-14}$.

### Normalisation and probabilities

With $A$ fixed by $\int|\psi|^2dx=1$,

$$\int|\psi|^2dx=A^2\left[a\pm\frac{\sin 2ka}{2k}+\frac{\{\cos^2ka,\ \sin^2ka\}}{\kappa}\right],$$

upper sign and $\cos^2$ for even states, lower sign and $\sin^2$ for odd states. The last term is the probability *outside* the well, so the probability of finding the particle in the classically forbidden region is available in closed form.

## Limits that serve as checks

In extreme cases the answer is known in a simpler way. A correct code must reproduce these.

**Deep well ($z_0\to\infty$).** The wavefunction penetrates a distance $1/\kappa$ on each side, so the well behaves as an infinite well of width $2a+2/\kappa$. With $\kappa a\to z_0$ the ground state becomes

$$\frac{E_1+V_0}{E_1^\infty}\to 1-\frac{2}{z_0},\qquad E_1^\infty=\frac{\pi^2\hbar^2}{8ma^2}.$$

This is the leading term only. At $z_0=10$ it gives 0.80 against the exact 0.826.

![Approach to the infinite well](../../results/figures/finite_well_infinite_limit.png)

**Weak well ($z_0\to0$).** Only one state survives, and for $z_0\ll1$ one finds $\kappa a\approx z_0^2$, so

$$E_1\approx-\frac{2ma^2V_0^2}{\hbar^2},$$

the binding energy of a delta potential $-2aV_0\,\delta(x)$ with the same area.

**Hellmann–Feynman.** Since $\partial H/\partial V_0=-\Theta(a-|x|)$,

$$\frac{\partial E_n}{\partial V_0}=-P_n(\text{inside})=-(1-P_n(\text{outside})).$$

This ties the energies (from the roots) to the probabilities (from the normalisation integral) and checks both at once.

## Numerical method

The Hamiltonian is the same sparse tridiagonal matrix as for the infinite well and the oscillator, on a Dirichlet box $[-X,X]$. Two choices are specific to the finite well.

**The box.** A bound state decays like $e^{-\kappa|x|}$, so the box changes its energy by roughly $e^{-2\kappa(X-a)}$. The default is $X=a+12/\kappa_{\min}$ from the most weakly bound state, which puts the amplitude at the wall at $e^{-12}$ (so $e^{-24}$ in the probability), clipped to $[3a,40a]$. The clip is a safeguard against a state at the threshold requiring an unbounded box; a state weak enough to hit it is distorted by the wall, its energy can be badly wrong, and `solve` issues a warning.

**The step.** The potential is discontinuous, so how it is sampled matters. Sampling $V$ at the grid points gives an error that is first order and irregular, depending on where the edge falls between points. The code instead uses the **cell average**

$$V_j=\frac1h\int_{x_j-h/2}^{x_j+h/2}V(x)\,dx,$$

which equals $-V_0$ in the interior, $0$ outside, and a fraction of $-V_0$ in the cell holding the edge. The error is then observed to be $O(h^2)$ for every alignment tried, but its coefficient depends on the edge's position inside its cell: for the ground state it ranges over about $-0.05$ to $+0.044$ times $(h/a)^2$, and equals $0.0434(h/a)^2$ when the edge sits on a grid point at every refinement. A convergence study therefore uses grids on which the alignment is fixed (box $6a$, $N+1=12m$). With arbitrary $N$ the fitted slope can come out anywhere from about 1.5 to 2.1.

![Alignment-dependent coefficient](../../results/figures/finite_well_alignment.png)

The cell-averaged Hamiltonian is not variational, so the numerical energies can fall slightly below the exact ones.

## Penetration

Outside the well the probability density falls off as $|\psi_n|^2\propto e^{-2\kappa_n|x|}$. The distance $1/\kappa_n$ is called the penetration depth. On a plot with a logarithmic vertical axis this decay appears as a straight line. The highest state is bound only weakly, so it reaches farthest into the walls.

![Exponential tails and forbidden-region probability](../../results/figures/finite_well_penetration.png)

## References

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018), section 2.6.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer (1994), chapter 5.
