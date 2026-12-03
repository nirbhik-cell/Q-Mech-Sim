# The infinite square well

## Problem

The infinite square well, or particle in a box, is the simplest bound quantum system. A particle of mass $m$ moves freely between two walls at $x=0$ and $x=L$ that it can never cross:

$$V(x)=\begin{cases}0 & 0<x<L\\ \infty & \text{otherwise.}\end{cases}$$

The wavefunction $\psi$ tells us where the particle is likely to be: $|\psi|^2$ is the probability density. Outside the well $\psi=0$. Inside, the time-independent Schrödinger equation is

$$-\frac{\hbar^2}{2m}\frac{d^2\psi}{dx^2}=E\,\psi,\qquad \psi(0)=\psi(L)=0.$$

## Exact solution

The solutions are standing waves, like those on a guitar string held at both ends. With $k^2=2mE/\hbar^2$ the general solution is $A\sin kx+B\cos kx$. The condition $\psi(0)=0$ forces $B=0$, and $\psi(L)=0$ forces $\sin kL=0$, so $k_n=n\pi/L$. Normalising $\int_0^L|\psi|^2dx=1$ gives

$$\psi_n(x)=\sqrt{\frac{2}{L}}\sin\frac{n\pi x}{L},\qquad E_n=\frac{n^2\pi^2\hbar^2}{2mL^2},\qquad n=1,2,\dots$$

What this tells us, each point checked numerically in the validation report:

- **Quantisation.** Only discrete energies occur. The confinement forces a whole number of half wavelengths into the box.
- **Zero-point energy.** The lowest energy $E_1=\pi^2\hbar^2/2mL^2$ is not zero. A state with $E=0$ would have $\psi''=0$, a straight line, which cannot vanish at both walls.
- **Spacing.** $E_{n+1}-E_n=(2n+1)E_1$ grows linearly with $n$, so gaps are $3E_1,5E_1,7E_1,\dots$
- **Orthonormality.** $\int_0^L\psi_m\psi_n\,dx=\delta_{mn}$, as the eigenfunctions of a Hermitian operator must satisfy.
- **Nodes.** $\psi_n$ has $n-1$ interior nodes.

## Moments and the uncertainty principle

The symbol $\langle\ \rangle$ means an average over many measurements, and $\Delta$ means the typical spread around that average. Heisenberg's principle says the spreads in position and momentum cannot both be small: $\Delta x\,\Delta p\ge\hbar/2$. By symmetry $\langle x\rangle=L/2$ and $\langle p\rangle=0$ for every $n$. Direct integration gives

$$\langle x^2\rangle=L^2\left(\frac13-\frac1{2n^2\pi^2}\right),\qquad \langle p^2\rangle=\left(\frac{n\pi\hbar}{L}\right)^2,$$

so

$$\Delta x=L\sqrt{\frac1{12}-\frac1{2n^2\pi^2}},\qquad \Delta p=\frac{n\pi\hbar}{L},\qquad
\frac{\Delta x\,\Delta p}{\hbar/2}=n\pi\sqrt{\frac13-\frac2{n^2\pi^2}}.$$

For $n=1$ this is $\sqrt{\pi^2/3-2}\approx1.136$, above the Heisenberg bound of 1, and it grows with $n$. The well is not a minimum-uncertainty system. The harmonic oscillator ground state, in Phase 2, is.

## Dimensionless units

To keep numbers near 1, we choose units in which the constants disappear. The numerical work uses $\hbar=m=1$ and $L=1$. Then $E_n=n^2\pi^2/2$, so $E_1\approx4.9348$. Energies in figures are quoted in units of $E_1$ and lengths in units of $L$. In SI units an electron in a 1 nm well has $E_1=0.376$ eV, which the test suite reproduces.

## Reading list

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018), section 2.2.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer (1994), chapter 5.
