# The quantum harmonic oscillator

## Problem

The harmonic oscillator is a particle pulled back toward the centre by a force that grows with distance, like a mass on a spring. It matters because almost any smooth potential looks like this close to its lowest point. A particle of mass $m$ in the potential $V(x)=\tfrac12m\omega^2x^2$ obeys

$$-\frac{\hbar^2}{2m}\psi''+\tfrac12m\omega^2x^2\psi=E\psi,\qquad \psi\to0\ (|x|\to\infty).$$

The natural length is the oscillator length $\ell=\sqrt{\hbar/m\omega}$. With $\xi=x/\ell$ and $\epsilon=E/\hbar\omega$ the equation becomes $-\tfrac12\psi_{\xi\xi}+\tfrac12\xi^2\psi=\epsilon\psi$, with no parameters left. This is why the dimensionless runs with $\hbar=m=\omega=1$ lose no generality.

## Exact solution

Normalisable solutions exist only for

$$E_n=\hbar\omega\left(n+\tfrac12\right),\qquad
\psi_n(x)=\frac{1}{\sqrt{2^nn!\sqrt\pi\,\ell}}\,H_n\!\left(\frac x\ell\right)e^{-x^2/2\ell^2},\qquad n=0,1,2,\dots$$

where $H_n$ are the Hermite polynomials. The code evaluates $\psi_n$ with the equivalent recurrence

$$\psi_{k+1}=\sqrt{\tfrac{2}{k+1}}\,\xi\,\psi_k-\sqrt{\tfrac{k}{k+1}}\,\psi_{k-1},$$

which never forms $n!$ or $H_n$ separately and so does not overflow at large $n$. It is tested against `scipy.special.eval_hermite`.

Features, each checked numerically in the validation report:

- **Equal spacing.** Every gap is $\hbar\omega$. This is special to the oscillator: the infinite well has gaps growing as $2n+1$.
- **Zero-point energy.** $E_0=\hbar\omega/2\neq0$. A particle cannot sit at rest at the bottom of the potential, because that would fix both $x$ and $p$.
- **Parity.** $\psi_n(-x)=(-1)^n\psi_n(x)$.
- **Virial theorem.** $\langle T\rangle=\langle V\rangle=E_n/2$ in every eigenstate.

## Zero-point energy from the uncertainty principle

A short argument gives the exact answer. For any state $E=\langle p^2\rangle/2m+\tfrac12m\omega^2\langle x^2\rangle\ge\Delta p^2/2m+\tfrac12m\omega^2\Delta x^2$ (for $\langle x\rangle=\langle p\rangle=0$ this is an equality). With $\Delta x\,\Delta p\ge\hbar/2$,

$$E\ge\frac{\hbar^2}{8m\,\Delta x^2}+\tfrac12m\omega^2\Delta x^2.$$

The right side is minimised at $\Delta x^2=\hbar/2m\omega=\ell^2/2$, where it equals $\hbar\omega/2$. Squeezing the particle towards the origin lowers the potential energy but raises the kinetic energy, and the balance sets $E_0$. The ground state saturates the bound, $\Delta x\,\Delta p=\hbar/2$.

## Moments

By parity $\langle x\rangle=\langle p\rangle=0$. Using the ladder-operator algebra,

$$\Delta x=\ell\sqrt{n+\tfrac12},\qquad \Delta p=\frac\hbar\ell\sqrt{n+\tfrac12},\qquad \frac{\Delta x\,\Delta p}{\hbar/2}=2n+1.$$

Only the ground state is a minimum-uncertainty state (a Gaussian). Contrast the infinite well, where no state is.

## Classical against quantum

How does the quantum particle compare with an ordinary swinging mass? A classical oscillator of energy $E_n$ has amplitude $A_n=\sqrt{2E_n/m\omega^2}=\ell\sqrt{2n+1}$ and spends time $dt=dx/|v|$ in $dx$, so its position density is

$$P_{\rm cl}(x)=\frac{1}{\pi\sqrt{A_n^2-x^2}},\qquad |x|<A_n,$$

peaked at the turning points, where the particle is slow, with a minimum at the centre. The quantum ground state has the opposite shape, a single peak at the centre, and it extends into the **classically forbidden region** $|x|>A_0=\ell$. The ground-state probability of finding the particle there is

$$P(|x|>\ell)=\operatorname{erfc}(1)=0.1573.$$

As $n$ grows, the quantum density oscillates rapidly about the classical curve and, averaged over a few wavelengths, approaches it (the correspondence principle). The forbidden-region probability falls slowly, roughly as $n^{-1/3}$.

## Numerical points specific to this problem

- The oscillator is posed on a finite box $[-a,a]$ with $\psi=0$ at the ends. The true wavefunction falls as $e^{-\xi^2/2}$, so the box changes a level only if $a$ is not several $\ell$ beyond its turning point. The default $a=10\ell$ makes this negligible for the lowest 30 levels, and a test shows that a box of $1.5\ell$ visibly raises the ground energy.
- Unlike the infinite well, the eigenvectors of the difference matrix are *not* exact samples of the true solution, so eigenfunctions carry an $O(h^2)$ error as well as the eigenvalues.
- The leading eigenvalue error follows from first-order perturbation theory. The central difference gives $D_2\psi=\psi''+\frac{h^2}{12}\psi''''+O(h^4)$, so $H_h=H-\frac{\hbar^2h^2}{24m}\partial_x^4$ and
$$E_n^{(h)}-E_n\approx-\frac{\hbar^2h^2}{24m}\int\psi_n\psi_n''''\,dx=-\frac{\hbar^2h^2}{24m}\int(\psi_n'')^2dx.$$
Since $\int(\psi_n'')^2dx=\langle p^4\rangle/\hbar^4=\frac{3}{4\ell^4}(2n^2+2n+1)$, the relative error is, in units $\hbar=m=\omega=1$,

$$\frac{E_n-E_n^{(h)}}{E_n}\approx\frac{h^2\,(2n^2+2n+1)}{32\,(n+\frac12)},$$

which is $h^2/16$ for the ground state and grows roughly linearly with $n$. The test suite checks this prediction for $n=0\dots5$ to 2%.

## Reading list

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018), section 2.3.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer (1994), chapter 7.
