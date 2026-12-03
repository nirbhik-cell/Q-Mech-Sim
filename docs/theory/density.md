# Density matrices and decoherence

## Scope

A wavefunction describes a system that is completely known and left alone. Real systems are often neither. We may only know that a system is in one of several states, or it may be entangled with something we cannot see. A density matrix handles both cases.

The examples use one or two qubits (two state systems), and one qubit surrounded by a few others. Index 0 means spin up, taken to be the excited state, and $\sigma_-=|{\downarrow}\rangle\langle{\uparrow}|$ is the operator that lowers it.

## Density matrices

A density matrix is Hermitian, positive semidefinite and has unit trace. A mixture is $\rho=\sum_ip_i|\psi_i\rangle\langle\psi_i|$, and $\langle A\rangle=\mathrm{Tr}(\rho A)$. Different ensembles can give the same $\rho$ and then no measurement distinguishes them.

Several numbers summarise a state:

- Purity $\mathrm{Tr}\,\rho^2$ lies between $1/d$ and $1$.
- Von Neumann entropy $S=-\mathrm{Tr}\,\rho\ln\rho$ lies between $0$ and $\ln d$.
- Fidelity $F=\big(\mathrm{Tr}\sqrt{\sqrt\rho\,\sigma\sqrt\rho}\big)^2$ and trace distance $\tfrac12\mathrm{Tr}|\rho-\sigma|$ compare two states.
- For a qubit $\rho=\tfrac12(1+\mathbf r\cdot\boldsymbol\sigma)$ with $|\mathbf r|\le1$ and purity $\tfrac12(1+r^2)$.

## Composite systems

When a system has two parts, $A$ and $B$, we often want to describe $A$ alone. This is done by "tracing out" $B$. The reduced state of part $A$ is $\rho_A=\mathrm{Tr}_B\,\rho$; it reproduces every expectation value of operators acting on $A$ alone. For a pure joint state the two reduced states have the same entropy, which measures their entanglement. A Bell state is pure while each of its qubits is maximally mixed.

For two qubits in any state the concurrence is $C=\max(0,\lambda_1-\lambda_2-\lambda_3-\lambda_4)$, where the $\lambda_i$ are the square roots, in decreasing order, of the eigenvalues of $\rho(\sigma_y\otimes\sigma_y)\rho^*(\sigma_y\otimes\sigma_y)$.

## Quantum channels

A channel is a rule that turns one density matrix into another, such as the effect of noise. A physically allowed channel can be written in Kraus form $\rho\to\sum_kK_k\rho K_k^\dagger$ with $\sum_kK_k^\dagger K_k=1$. It is completely positive exactly when its Choi matrix is positive semidefinite. Positivity alone is not enough: the transpose is positive, but applied to half of a Bell pair it produces a negative eigenvalue.

| channel | action on the Bloch vector |
|---|---|
| dephasing, probability $p$ | $(1-2p)r_x,\ (1-2p)r_y,\ r_z$ |
| bit flip, probability $p$ | $r_x,\ (1-2p)r_y,\ (1-2p)r_z$ |
| depolarizing, probability $p$ | $(1-p)\,\mathbf r$ |
| amplitude damping, probability $g$ | $\sqrt{1-g}\,r_x,\ \sqrt{1-g}\,r_y,\ (1-g)r_z-g$ |

![Images of the Bloch ball under four channels](../../results/figures/density_channels.png)

## The Lindblad equation

This equation describes a system that leaks information into surroundings which forget it at once. The first term is ordinary quantum motion and the sum describes the noise:

$$\dot\rho=-\frac i\hbar[H,\rho]+\sum_k\gamma_k\Big(L_k\rho L_k^\dagger-\tfrac12\{L_k^\dagger L_k,\rho\}\Big),\qquad\gamma_k\ge0 .$$

For a constant generator the solution is $\rho(t)=e^{\mathcal Lt}\rho(0)$. With column stacking, $\mathrm{vec}(A\rho B)=(B^T\otimes A)\,\mathrm{vec}\,\rho$, so $\mathcal L$ is a $d^2\times d^2$ matrix.

**Qubit relaxation.** Three jump operators give a longitudinal time $T_1$, a transverse time $T_2$ and an equilibrium value $s_{\rm eq}$ of $\langle\sigma_z\rangle$: rates $(1-s_{\rm eq})/2T_1$ for $\sigma_-$, $(1+s_{\rm eq})/2T_1$ for $\sigma_+$, and $\Gamma_\varphi/2$ for $\sigma_z$ with $\Gamma_\varphi=1/T_2-1/2T_1$. Since rates are non-negative, $T_2\le2T_1$. The Bloch vector then obeys

$$\dot{\mathbf s}=\boldsymbol\omega\times\mathbf s-\Big(\frac{s_x}{T_2},\ \frac{s_y}{T_2},\ \frac{s_z-s_{\rm eq}}{T_1}\Big).$$

For a level spacing $\hbar\omega$ at temperature $T$, $s_{\rm eq}=-\tanh(\hbar\omega/2k_BT)$ gives the Boltzmann population ratio $e^{-\hbar\omega/k_BT}$.

**Damped Rabi oscillation.** On resonance in the rotating frame with $T_1=T_2=T$ and $s_{\rm eq}=0$, $\langle\sigma_z\rangle=e^{-t/T}\cos\omega_1t$.

## Decay of entanglement

Entanglement is the link between two particles that have no separate states of their own. Noise destroys it. Give each qubit of a pair its own environment and let $g=1-e^{-\Gamma t}$. Under dephasing that multiplies each qubit's coherence by $e^{-\Gamma t}$, the state $\Phi^+$ has $C=e^{-2\Gamma t}$. Under amplitude damping $\Psi^+$ has $C=e^{-\Gamma t}$ and $\Phi^+$ has $C=e^{-2\Gamma t}$. The state $\beta|{\uparrow\uparrow}\rangle+\alpha|{\downarrow\downarrow}\rangle$ with $\alpha<\beta$ has

$$C=\max\big(0,\;2(1-g)(\alpha\beta-g\beta^2)\big),$$

which reaches zero at the finite value $g=\alpha/\beta$: entanglement sudden death, although each local coherence only decays exponentially.

## Decoherence from an environment

Couple a qubit to $N$ spins through $H=\tfrac\hbar2\sigma_z\otimes\sum_kg_k\sigma_z^k$, with every environment spin initially in $|+\rangle$. The joint state stays pure. Tracing out the environment leaves the populations unchanged and multiplies the coherence by

$$\prod_{k=1}^N\cos g_kt .$$

This is the overlap of the two environment states that accompany system up and system down: the more the environment records which one occurred, the less interference remains. For short times the product is close to $\exp(-t^2\sum_kg_k^2/2)$. A single spin gives complete revivals; with many incommensurate couplings revivals become small and rare.
