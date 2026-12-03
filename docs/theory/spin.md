# Spin-1/2

## Scope

Spin is a property of particles such as the electron. For spin 1/2, measuring it along any direction gives only one of two answers, "up" or "down". The state is therefore a pair of complex numbers, every measurable quantity is a $2\times2$ matrix, and the motion is ordinary matrix arithmetic. Nearly everything has an exact formula, which makes spin a clear place to see how quantum measurement and rotation work.

## Pauli algebra

Three matrices, named after Pauli, describe spin along the $x$, $y$ and $z$ directions. In the basis of $\sigma_z$,

$$\sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
\sigma_y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
\sigma_z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},$$

$$\sigma_i\sigma_j=\delta_{ij}+i\epsilon_{ijk}\sigma_k,\qquad [\sigma_i,\sigma_j]=2i\epsilon_{ijk}\sigma_k,\qquad \{\sigma_i,\sigma_j\}=2\delta_{ij}.$$

Each is Hermitian, traceless, squares to the identity and has determinant $-1$. The spin operators $S_i=\tfrac\hbar2\sigma_i$ obey $[S_i,S_j]=i\hbar\epsilon_{ijk}S_k$ and $S^2=\tfrac34\hbar^2$, which is $s(s+1)\hbar^2$ for $s=\tfrac12$. For a unit vector $\hat n$, $(\hat n\cdot\sigma)^2=1$, so its eigenvalues are $\pm1$.

## The Bloch sphere

Every state of one spin can be drawn as an arrow from the centre of a sphere to its surface. A normalised state $\psi=(a,b)$ determines its Bloch vector $\mathbf s=\langle\boldsymbol\sigma\rangle$, which has unit length. With polar angles $(\theta,\phi)$,

$$|\hat n,+\rangle=\cos\frac\theta2\,|{\uparrow}\rangle+e^{i\phi}\sin\frac\theta2\,|{\downarrow}\rangle,\qquad \mathbf s=\hat n .$$

A global phase does not change $\mathbf s$. The state with $\mathbf s=-\hat n$ is orthogonal to the state with $\mathbf s=\hat n$: opposite points on the sphere are orthogonal states.

## Measurement

Measuring $\hat n\cdot\mathbf S$ gives $\pm\hbar/2$ with probabilities $P_\pm=|\langle\hat n,\pm|\psi\rangle|^2=\tfrac12(1\pm\mathbf s\cdot\hat n)$ and leaves the spin in the matching eigenstate. After preparing spin up along $\hat n_1$ and measuring along $\hat n_2$ at angle $\alpha$,

$$P(+)=\tfrac12(1+\cos\alpha)=\cos^2\frac\alpha2 .$$

Sequential measurements show that non-commuting observables cannot be sharp together: $z{+}\to x{+}\to z$ makes the two $z$ outcomes equally likely again.

**Uncertainty.** Robertson's relation with $[S_x,S_y]=i\hbar S_z$ is $\Delta S_x\,\Delta S_y\ge\tfrac\hbar2|\langle S_z\rangle|$. For any pure state $\Delta S_x^2+\Delta S_y^2+\Delta S_z^2=s(s+1)\hbar^2-|\langle\mathbf S\rangle|^2=\tfrac12\hbar^2$.

## Rotations and spinors

A rotation by $\alpha$ about $\hat n$ is

$$U=e^{-i\alpha\,\hat n\cdot\sigma/2}=\cos\frac\alpha2-i\sin\frac\alpha2\,\hat n\cdot\sigma .$$

It rotates the Bloch vector by $\alpha$ (right-handed). The half angles mean $U(2\pi)=-1$: the Bloch vector returns, the state changes sign, and only $4\pi$ restores the spinor. A global sign is unobservable, so probabilities are unchanged; the sign matters only when the rotated state is interfered with an unrotated one.

## Magnetic field: Larmor precession

For a particle of gyromagnetic ratio $\gamma$ in a field $\mathbf B$, $H=-\gamma\,\mathbf B\cdot\mathbf S$. Writing every Hamiltonian as $H=\tfrac\hbar2\boldsymbol\omega\cdot\boldsymbol\sigma$, the Heisenberg equation gives

$$\dot{\mathbf s}=\boldsymbol\omega\times\mathbf s,\qquad U(t)=\cos\frac{|\omega|t}2-i\,\hat\omega\cdot\sigma\,\sin\frac{|\omega|t}2 ,$$

so the Bloch vector rotates rigidly about $\boldsymbol\omega$ at angular frequency $|\omega|$: the angle to the field is constant, and so is $\langle H\rangle$. For an electron, $|\omega|=\gamma_eB$ with $\gamma_e=g_ee/2m_e$ (CODATA 2018, $g_e=2.00231930436256$), which is $1.76085963\times10^{11}\ \mathrm{rad\,s^{-1}T^{-1}}$, or $28.0249$ GHz per tesla.

## Rabi oscillations

A steady field makes the spin precess. Adding a smaller field that rotates at the right rate can turn the spin completely over and back again. A static field along $z$ plus a transverse field of strength $\omega_1$ rotating at frequency $\omega$,

$$H(t)=\tfrac\hbar2\big[\omega_0\sigma_z+\omega_1(\cos\omega t\,\sigma_x+\sin\omega t\,\sigma_y)\big],$$

becomes static in the frame rotating with the field: $H'=\tfrac\hbar2(\Delta\sigma_z+\omega_1\sigma_x)$ with $\Delta=\omega_0-\omega$. Starting from spin up, the flip probability (frame-independent) is

$$P_\downarrow(t)=\frac{\omega_1^2}{\Omega^2}\sin^2\frac{\Omega t}{2},\qquad \Omega=\sqrt{\Delta^2+\omega_1^2}.$$

On resonance ($\Delta=0$) the spin flips completely after a $\pi$ pulse, $t=\pi/\omega_1$; off resonance the oscillation is faster and shallower, with maximum $\omega_1^2/\Omega^2$.

## Numerical integration for a time-dependent Hamiltonian

For a time-dependent $H$ the code advances by the exponential of a Hermitian $2\times2$ matrix, computed in closed form ($H=c\,\mathbb 1+\mathbf a\cdot\sigma\Rightarrow e^{-iH\,dt/\hbar}=e^{-ic\,dt/\hbar}[\cos|a|\tfrac{dt}\hbar-i\hat a\cdot\sigma\sin|a|\tfrac{dt}\hbar]$), so each step is exactly unitary:

- **midpoint**: $e^{-iH(t+h/2)h/\hbar}$, second order;
- **Magnus 4**: with $A=-iH/\hbar$ at the Gauss points $t+(\tfrac12\mp\tfrac{\sqrt3}6)h$, $\Omega=\tfrac h2(A_1+A_2)-\tfrac{\sqrt3}{12}h^2[A_1,A_2]$ and $\psi\to e^{\Omega}\psi$, fourth order.

The norm is conserved to rounding at any step; the step controls only the accuracy.

## Limitations

One spin only, no relaxation, noise or coupling to other degrees of freedom (see the density matrix notes), no multi-spin entanglement, and a classical (prescribed) field.

![Bloch sphere](../../results/figures/spin_bloch_larmor.png)
