# Phase 7 validation report: density matrices and decoherence

This report checks the density matrix calculations against exact formulas for noise, relaxation, entanglement and decoherence.

Numbers come from `scripts/decoherence_study.py` and `tests/test_density.py`. Raw data is in `results/data/decoherence_study.json`. Units are $\hbar=1$.

## Channels

| channel | largest completeness defect | smallest Choi eigenvalue |
|---|---|---|
| dephasing, $p=0.25$ | $1.1\times10^{-16}$ | $0$ |
| bit flip, $p=0.25$ | $1.1\times10^{-16}$ | $0$ |
| depolarizing, $p=0.4$ | $0$ | $0.2$ |
| amplitude damping, $g=0.6$ | $0$ | $0$ |

Smallest eigenvalues listed as zero are zero to rounding. Over 200 random input states, Hermiticity, trace and positivity defects of the outputs are at most $5.6\times10^{-16}$.

## Relaxation

![Lindblad evolution against the Bloch equations](../../results/figures/density_relaxation.png)

$\omega=2$, $T_1=6$, $T_2=4$, $s_{\rm eq}=-0.6$, starting from $|+\rangle$, to $t=20$:

- Lindblad solution against the Bloch equations: $4.2\times10^{-14}$;
- matrix exponential against `solve_ivp`: below $2\times10^{-13}$;
- fitted decay times $6.000$ and $4.000$;
- worst validity defect along the trajectory $2.7\times10^{-15}$; steady $\langle\sigma_z\rangle=-0.6$.

## Thermal steady state

| $k_BT/\hbar\omega$ | 0.2 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|
| $p_\uparrow/p_\downarrow$ | 0.006738 | 0.135335 | 0.367879 | 0.606531 | 0.818731 |

The ratios agree with the Boltzmann factor to about $10^{-16}$.

## Damped Rabi oscillations

![Damped Rabi oscillations](../../results/figures/density_damped_rabi.png)

For $T_1=T_2\in\{2,6,20\}$ the inversion matches $e^{-t/T}\cos\omega_1t$ to $3.4\times10^{-15}$.

## Entanglement

![Decay of concurrence](../../results/figures/density_entanglement.png)

The numerical Wootters concurrence matches the four closed forms over $0\le\Gamma t\le2$ to $6.3\times10^{-13}$. The state $\sqrt{0.8}|{\uparrow\uparrow}\rangle+\sqrt{0.2}|{\downarrow\downarrow}\rangle$ loses all entanglement at $g=0.5$ ($\Gamma t=\ln2$). A Bell pair has global purity 1, reduced purity 0.5 and reduced entropy 1 bit.

## Spin environment

![Coherence of a qubit coupled to N spins](../../results/figures/density_central_spin.png)

Couplings drawn uniformly from $[0.2,1.0]$ with a fixed seed. The partial trace of the full $2^{N+1}$-dimensional state matches $\prod_k\cos g_kt$ to $2.5\times10^{-15}$.

| $N$ | 1 | 3 | 6 | 12 |
|---|---|---|---|---|
| mean coherence magnitude for $4<t\le12$ | 0.636 | 0.269 | 0.100 | 0.0105 |

For $N=12$ and $t\le0.5$ the Gaussian short-time form is within $7.9\times10^{-3}$. With $N=1$ the coherence returns completely.

## Test coverage

`tests/test_density.py` checks the defining properties of density matrices and each way they can fail, purity and entropy bounds, fidelity and trace distance, partial traces of product and random states, concurrence, complete positivity and Bloch maps of the channels, the failure of complete positivity for the transpose, vectorisation, the unitary limit, positivity of Lindblad evolution with random generators, agreement with the Bloch equations and a general ODE solver, thermal populations, the damped Rabi and concurrence closed forms, the environment product formula and input validation.

## Known limitations

- The master equation is Markovian with a constant generator. Memory effects and time-dependent rates or drives are not supported (the damped Rabi case works in the rotating frame).
- The rates are chosen by hand to give $T_1$, $T_2$ and equilibrium; they are not derived from a microscopic bath.
- Matrices are dense and the superoperator has size $d^2\times d^2$, so this is practical for small systems only.
- The spin environment is pure dephasing: it exchanges no energy, has no internal dynamics and starts in a product state.
- Concurrence applies to two qubits only; no entanglement measure for larger mixed states is provided.
- Concurrence involves square roots of near-zero eigenvalues, so for separable states it is accurate to about $10^{-8}$ rather than machine precision.
