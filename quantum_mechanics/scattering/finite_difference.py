r"""Scattering on a grid with exactly transparent boundaries.

For a general potential :math:`V(x)` that vanishes at both ends of the box, solve
:math:`(H-E)\psi=0` for the scattering state with an incident wave from the left and only
outgoing waves at the ends. The boundary conditions use the *discrete* plane wave of the
difference operator, :math:`\psi_j\propto e^{iqx_j}` with

.. math:: E = \frac{\hbar^2}{mh^2}\,(1-\cos qh),

and not the continuum :math:`q=\sqrt{2mE}/\hbar`. A wave that satisfies the discrete equation then
leaves the box with no reflection, to rounding error: the ghost points are set by
:math:`\psi_{N+1}=e^{iqh}\psi_N` on the right and, with the incident wave
:math:`e^{iq(x-x_{\min})}` subtracted, on the left. The result is a complex tridiagonal system
solved directly.

The transmission and reflection coefficients, :math:`T=|t|^2` and :math:`R=|r|^2`, satisfy
:math:`R+T=1` exactly (to rounding error) because the discrete current is conserved.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


class GridScattering(NamedTuple):
    transmission: float
    reflection: float
    wavefunction: np.ndarray  # on the interior grid points
    q: float  # discrete wavenumber used for the incident wave


def discrete_wavenumber(energy: float, spacing: float, units: UnitSystem) -> float:
    """The q with E = (hbar^2/m h^2)(1 - cos qh). Requires E below the band top 2 hbar^2/(m h^2)."""
    arg = 1.0 - units.mass * spacing**2 * energy / units.hbar**2
    if not -1.0 < arg < 1.0:
        raise ValueError(
            "energy is outside the band of the difference operator; use a finer grid "
            "(m E h^2 / hbar^2 must lie in (0, 2))"
        )
    return float(np.arccos(arg) / spacing)


def scatter_on_grid(
    grid: Grid1D,
    potential: np.ndarray,
    energy: float,
    units: UnitSystem = DIMENSIONLESS,
    lead_tolerance: float = 1e-8,
) -> GridScattering:
    """Transmission and reflection of a particle of ``energy`` incident from the left.

    ``potential`` holds V at the interior grid points and must be (numerically) zero at the first
    and last point, so that both leads are free.
    """
    v = np.asarray(potential, dtype=float)
    if v.shape != (grid.n_points,):
        raise ValueError("potential must have one value per interior grid point")
    scale = max(float(np.max(np.abs(v))), 1.0)
    if abs(v[0]) > lead_tolerance * scale or abs(v[-1]) > lead_tolerance * scale:
        raise ValueError("the potential must vanish at both ends of the box (free leads)")

    h = grid.spacing
    q = discrete_wavenumber(energy, h, units)
    t = units.hbar**2 / (2.0 * units.mass * h**2)
    phase = np.exp(1j * q * h)

    diagonal = (2.0 * t + v - energy).astype(complex)
    diagonal[0] -= t * phase
    diagonal[-1] -= t * phase
    off = np.full(grid.n_points - 1, -t, dtype=complex)
    system = diags([off, diagonal, off], offsets=[-1, 0, 1], format="csc")
    rhs = np.zeros(grid.n_points, dtype=complex)
    rhs[0] = t * (1.0 - phase**2)

    psi = spsolve(system, rhs)
    x_rel_last = grid.n_points * h  # last interior point measured from x_min
    t_amp = psi[-1] * np.exp(-1j * q * x_rel_last)
    r_amp = (psi[0] - phase) * phase
    return GridScattering(float(abs(t_amp) ** 2), float(abs(r_amp) ** 2), psi, q)


def transmission_spectrum(
    grid: Grid1D,
    potential: np.ndarray,
    energies: np.ndarray,
    units: UnitSystem = DIMENSIONLESS,
) -> np.ndarray:
    """T(E) on the grid for each energy."""
    return np.array(
        [scatter_on_grid(grid, potential, float(e), units).transmission for e in energies]
    )
