# Finite differences, sparse matrices and eigensolvers

A computer cannot store a function at every point. This page explains how the wavefunction becomes a list of numbers, how the Schrödinger equation becomes a matrix problem, and how large the resulting error is.

## Grid and boundary conditions

The solver uses $N$ *interior* points $x_j=jh$, $j=1,\dots,N$, with $h=L/(N+1)$. The wall values $\psi_0=\psi_{N+1}=0$ are not unknowns. Fixing the value at a wall like this is called a Dirichlet condition, and here it holds exactly. For a general potential on $[x_{\min},x_{\max}]$ the same grid is used with the walls placed at the box edges (the computational box).

## Second derivative

The second derivative measures how much a value differs from the average of its neighbours, so it can be estimated from three neighbouring points. Taylor expansion of $\psi(x\pm h)$ gives

$$\frac{\psi_{j+1}-2\psi_j+\psi_{j-1}}{h^2}=\psi''(x_j)+\frac{h^2}{12}\psi''''(x_j)+O(h^4).$$

The scheme is second order: halving $h$ cuts the truncation error by four. The Hamiltonian matrix is

$$H=-\frac{\hbar^2}{2m}D_2+\operatorname{diag}(V),\qquad
D_2=\frac1{h^2}\begin{pmatrix}-2&1&&\\1&-2&1&\\&\ddots&\ddots&\ddots\\&&1&-2\end{pmatrix}.$$

$H$ is real, symmetric and tridiagonal, with $3N-2$ non-zeros. It is stored as a SciPy CSR matrix, so memory and matrix-vector products are $O(N)$.

## An exact result for the discrete problem

For $V=0$ the eigenvectors of $D_2$ are $v^{(n)}_j=\sin\frac{n\pi j}{N+1}$ with eigenvalues $-\frac{2}{h^2}\bigl(1-\cos\frac{n\pi}{N+1}\bigr)$. So the matrix eigenvalues are

$$E_n^{(h)}=\frac{\hbar^2}{mh^2}\left(1-\cos\frac{n\pi h}{L}\right)=E_n\left[1-\frac{(n\pi h/L)^2}{12}+O(h^4)\right].$$

Three consequences, all tested:

1. The relative energy error is $\approx(n\pi h/L)^2/12$: second order in $h$, growing as $n^2$ with level index. High levels need finer grids. A rule of thumb is that a level is resolved to relative error $\varepsilon$ if $n\pi h/L<\sqrt{12\varepsilon}$.
2. The sampled eigenvectors are *exactly* $\sin(n\pi x_j/L)$, so the numerical eigenfunction differs from the analytic one only by rounding error ($\sim10^{-12}$), not by $O(h^2)$. For this special case all the discretisation error sits in the eigenvalues.
3. Because the exact discrete spectrum is known, solver error (ARPACK / LAPACK) can be separated from discretisation error. The tests check that the solver reproduces $E_n^{(h)}$ to $10^{-11}$ relative.

For a general potential neither the eigenvector statement nor the closed form holds, but the $O(h^2)$ behaviour of eigenvalues does, for smooth $V$.

## Eigensolvers

The allowed energies are the eigenvalues of the matrix, and the wavefunctions are its eigenvectors. Two ways of finding them are provided.

- **sparse**: ARPACK `eigsh` in shift-invert mode. The shift $\sigma$ is a Gershgorin lower bound of the spectrum minus a small margin, so the smallest eigenvalues of $H$ become the largest of $(H-\sigma)^{-1}$, which Lanczos finds in a handful of iterations. Each iteration is a sparse LU solve, $O(N)$ for a tridiagonal matrix.
- **dense**: LAPACK `eigh` on the full matrix, $O(N^3)$. Used for small problems and as an independent cross-check.

The timings in the validation report show the sparse solve growing roughly linearly in $N$ while the dense one grows roughly cubically.

## Normalisation and sign

Eigenvectors are scaled so that $\sum_j|\psi_j|^2h=1$, the discrete form of $\int|\psi|^2dx$. The overall sign (a phase, in the complex case) is arbitrary, so the code fixes it by making the first non-negligible component positive. Degenerate eigenvalues, which do not occur in the 1D bound-state problems here, would only have an arbitrary orthonormal basis within the degenerate subspace; the solvers return an orthonormal set.

## Observables

Expectation values use the same discrete inner product, $\langle\phi|\psi\rangle=h\sum_j\phi_j^*\psi_j$. Momentum uses the central first-derivative matrix $D_1$ for $\langle p\rangle=-i\hbar\langle\psi|D_1|\psi\rangle$, and $D_2$ for $\langle p^2\rangle=-\hbar^2\langle\psi|D_2|\psi\rangle$. With this choice $\langle p^2\rangle=2mE$ holds to rounding error for eigenstates of the discrete Hamiltonian.

## Sources of numerical error

| Source | Behaviour | Where checked |
|---|---|---|
| Truncation of $D_2$ | $O(h^2)$, $\propto n^2$ | convergence study, $n^2$ error profile |
| Eigensolver tolerance | set by `tol` (0 = machine precision) | discrete-spectrum test |
| Rounding | $\sim10^{-15}$ in orthonormality | orthonormality test |
| Boundary condition | exact (Dirichlet) for the infinite well; approximate when a finite box stands in for open space | oscillator and finite well reports |

## References

- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*, SIAM (2007).
- W. H. Press et al., *Numerical Recipes*, 3rd ed., Cambridge University Press (2007), chapters 11 and 18.
- R. B. Lehoucq, D. C. Sorensen and C. Yang, *ARPACK Users' Guide*, SIAM (1998).
