r"""Time-stepping schemes for :math:`i\hbar\,\partial_t\psi = H\psi` on the Dirichlet grid.

All propagators share one interface, ``step(psi, t, dt) -> psi_new``, and act on the interior grid
values used everywhere else in the package. They differ in what they preserve and what they cost.

==================  ==========  ===============  =======================================
scheme              order       unitary          comment
==================  ==========  ===============  =======================================
spectral            exact       yes              diagonalises H once; static H only
Crank-Nicolson      2           yes              solves a tridiagonal system per step
split operator      2 (Strang)  yes              FFT-based; kinetic term exact
RK4 (explicit)      4           no               conditionally stable; contrast case
==================  ==========  ===============  =======================================

A time-dependent potential is passed as a callable ``V(t) -> array``. Crank-Nicolson and
split-operator then evaluate it at the midpoint of the step, which keeps them second order.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Callable

import numpy as np
import scipy.fft as sfft
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from quantum_mechanics.numerical.finite_difference import second_derivative_matrix
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem

Potential = np.ndarray | Callable[[float], np.ndarray]


class Propagator(ABC):
    """Common state: grid, units, kinetic matrix and the (possibly time-dependent) potential."""

    name: str = "propagator"
    supports_time_dependence: bool = True

    def __init__(
        self, grid: Grid1D, potential: Potential, units: UnitSystem = DIMENSIONLESS
    ) -> None:
        self.grid = grid
        self.units = units
        self._potential = potential
        self.time_dependent = callable(potential)
        if self.time_dependent and not self.supports_time_dependence:
            raise ValueError(f"{self.name} needs a time-independent potential")
        if not self.time_dependent:
            self._static_v = self._checked(np.asarray(potential, dtype=float))
        self.kinetic = (
            -units.kinetic_prefactor * second_derivative_matrix(grid.n_points, grid.spacing)
        ).tocsr()

    def _checked(self, v: np.ndarray) -> np.ndarray:
        if v.shape != (self.grid.n_points,):
            raise ValueError(f"potential must have shape ({self.grid.n_points},), got {v.shape}")
        return v

    def potential_at(self, t: float) -> np.ndarray:
        """Potential values on the grid at time ``t``."""
        if self.time_dependent:
            return self._checked(np.asarray(self._potential(t), dtype=float))  # type: ignore[operator]
        return self._static_v

    def hamiltonian(self, t: float = 0.0) -> sp.csr_matrix:
        """Sparse Hamiltonian at time ``t``."""
        return (self.kinetic + sp.diags(self.potential_at(t), format="csr")).tocsr()

    def energy(self, psi: np.ndarray, t: float = 0.0) -> float:
        r""":math:`\langle\psi|H(t)|\psi\rangle` for a state normalised to 1 on the grid."""
        h = self.grid.spacing
        hpsi = self.kinetic @ psi + self.potential_at(t) * psi
        return float(np.real(np.vdot(psi, hpsi)) * h)

    @abstractmethod
    def step(self, psi: np.ndarray, t: float, dt: float) -> np.ndarray:
        """Advance ``psi`` from ``t`` to ``t + dt``."""


class SpectralPropagator(Propagator):
    r"""Exact evolution under the discrete H, :math:`\psi(t)=\sum_n c_n e^{-iE_nt/\hbar}\phi_n`.

    The dense eigendecomposition is done once, so any time step costs :math:`O(N^2)` and has no
    temporal error at all. It is therefore the reference for the other schemes: the difference
    between them and this propagator is purely their time discretisation error. ``n_modes``
    keeps only the lowest modes (a truncated expansion).
    """

    name = "spectral"
    supports_time_dependence = False

    def __init__(
        self,
        grid: Grid1D,
        potential: Potential,
        units: UnitSystem = DIMENSIONLESS,
        n_modes: int | None = None,
    ) -> None:
        super().__init__(grid, potential, units)
        n = grid.n_points
        if n > 6000:
            raise ValueError("dense diagonalisation is limited to 6000 grid points")
        # H is real symmetric tridiagonal: use the dedicated banded solver
        diag = self.hamiltonian().diagonal()
        off = self.kinetic.diagonal(1)
        k = n if n_modes is None else int(n_modes)
        if not 1 <= k <= n:
            raise ValueError("n_modes must be between 1 and the number of grid points")
        self.n_modes = k
        self.energies, self.modes = la.eigh_tridiagonal(
            diag, off, select="i", select_range=(0, k - 1)
        )

    def step(self, psi: np.ndarray, t: float, dt: float) -> np.ndarray:
        coeff = self.modes.T @ psi
        return self.modes @ (np.exp(-1j * self.energies * dt / self.units.hbar) * coeff)


class CrankNicolson(Propagator):
    r"""Crank-Nicolson time stepping.

    The update is :math:`(1+i\tau H)\psi_{n+1}=(1-i\tau H)\psi_n` with :math:`\tau=\Delta t/2\hbar`.


    The Cayley transform of a Hermitian matrix is unitary, so the norm is conserved to rounding,
    and because it is a function of H alone it also conserves :math:`\langle H\rangle` exactly for a
    static potential. The error is second order, and the left-hand matrix is tridiagonal, so each
    step costs :math:`O(N)` after one factorisation (reused while ``dt`` and ``V`` are unchanged).
    """

    name = "Crank-Nicolson"

    def __init__(
        self, grid: Grid1D, potential: Potential, units: UnitSystem = DIMENSIONLESS
    ) -> None:
        super().__init__(grid, potential, units)
        self._cache_dt: float | None = None
        self._lu: spla.SuperLU | None = None
        self._rhs: sp.csr_matrix | None = None

    def _factor(self, t_mid: float, dt: float) -> tuple[spla.SuperLU, sp.csr_matrix]:
        a = 0.5j * dt / self.units.hbar
        ham = self.hamiltonian(t_mid)
        ident = sp.identity(self.grid.n_points, format="csc", dtype=complex)
        lu = spla.splu((ident + a * ham).tocsc(), permc_spec="NATURAL")
        return lu, (ident - a * ham).tocsr()

    def step(self, psi: np.ndarray, t: float, dt: float) -> np.ndarray:
        if self.time_dependent or self._lu is None or dt != self._cache_dt:
            self._lu, self._rhs = self._factor(t + 0.5 * dt, dt)
            self._cache_dt = dt
        assert self._lu is not None and self._rhs is not None
        return self._lu.solve(self._rhs @ psi)


class SplitOperator(Propagator):
    r"""Strang splitting, :math:`e^{-iV\Delta t/2\hbar}e^{-iT\Delta t/\hbar}e^{-iV\Delta t/2\hbar}`.

    The kinetic factor is exact in the sine-transform basis (a fast type-I DST), which diagonalises
    the Dirichlet Laplacian. With ``kinetic="fd"`` (default) the eigenvalues are those of the
    finite-difference matrix, :math:`T_n=\frac{\hbar^2}{mh^2}(1-\cos\frac{n\pi}{N+1})`, so the
    scheme propagates the *same* Hamiltonian as every other propagator here and differs from the
    spectral one only through the splitting error. ``kinetic="spectral"`` uses the continuum
    :math:`\hbar^2k_n^2/2m` with :math:`k_n=n\pi/L` instead.

    Each factor is unitary, so the norm is conserved to rounding. The splitting error is second
    order. The energy is not conserved: the scheme conserves a nearby "shadow" Hamiltonian, so
    :math:`\langle H\rangle` oscillates at :math:`O(\Delta t^2)` without a systematic drift.
    """

    name = "split operator"

    def __init__(
        self,
        grid: Grid1D,
        potential: Potential,
        units: UnitSystem = DIMENSIONLESS,
        kinetic: str = "fd",
    ) -> None:
        super().__init__(grid, potential, units)
        if kinetic not in ("fd", "spectral"):
            raise ValueError("kinetic must be 'fd' or 'spectral'")
        n = np.arange(1, grid.n_points + 1)
        if kinetic == "fd":
            self.kinetic_eigenvalues = (units.hbar**2 / (units.mass * grid.spacing**2)) * (
                1.0 - np.cos(n * np.pi / (grid.n_points + 1))
            )
        else:
            self.kinetic_eigenvalues = units.kinetic_prefactor * (n * np.pi / grid.length) ** 2
        self._cache_dt: float | None = None
        self._kin_phase: np.ndarray | None = None
        self._half_static: np.ndarray | None = None

    def step(self, psi: np.ndarray, t: float, dt: float) -> np.ndarray:
        hbar = self.units.hbar
        if self._cache_dt != dt:
            self._kin_phase = np.exp(-1j * self.kinetic_eigenvalues * dt / hbar)
            self._half_static = None
            self._cache_dt = dt
        if self.time_dependent:
            half = np.exp(-0.5j * self.potential_at(t + 0.5 * dt) * dt / hbar)
        else:
            if self._half_static is None:
                self._half_static = np.exp(-0.5j * self._static_v * dt / hbar)
            half = self._half_static
        coeff = sfft.dst(half * psi, type=1, norm="ortho")
        return half * sfft.dst(self._kin_phase * coeff, type=1, norm="ortho")  # type: ignore[operator]


class RungeKutta4(Propagator):
    r"""Classical fourth-order Runge-Kutta applied to :math:`\dot\psi=-iH\psi/\hbar`.

    Fourth order and cheap, but neither unitary nor unconditionally stable. Its amplification factor
    on the imaginary axis is :math:`|R(iy)|^2=1-y^6/72+\dots`, so the norm decays slowly (at
    :math:`O(\Delta t^6)` per step) and the scheme is unstable once :math:`y=E_{\max}\Delta t/\hbar`
    exceeds :math:`2\sqrt2`. It is here as the contrast that shows why the other three are used.
    """

    name = "RK4"

    def __init__(
        self, grid: Grid1D, potential: Potential, units: UnitSystem = DIMENSIONLESS
    ) -> None:
        super().__init__(grid, potential, units)
        self._emax: float | None = None

    @property
    def max_energy(self) -> float:
        """Largest eigenvalue of H (for the stability bound); the static-potential value."""
        if self._emax is None:
            ham = self.hamiltonian(0.0)
            self._emax = float(spla.eigsh(ham, k=1, which="LA", return_eigenvectors=False)[0])
        return self._emax

    @property
    def max_stable_dt(self) -> float:
        r""":math:`2\sqrt2\,\hbar/E_{\max}`, the imaginary-axis stability limit of RK4."""
        return 2.0 * np.sqrt(2.0) * self.units.hbar / self.max_energy

    def _rhs(self, psi: np.ndarray, t: float) -> np.ndarray:
        return (-1j / self.units.hbar) * (self.kinetic @ psi + self.potential_at(t) * psi)

    def step(self, psi: np.ndarray, t: float, dt: float) -> np.ndarray:
        k1 = self._rhs(psi, t)
        k2 = self._rhs(psi + 0.5 * dt * k1, t + 0.5 * dt)
        k3 = self._rhs(psi + 0.5 * dt * k2, t + 0.5 * dt)
        k4 = self._rhs(psi + dt * k3, t + dt)
        return psi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
