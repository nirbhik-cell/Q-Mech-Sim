r"""Initial states for time evolution."""

from __future__ import annotations

import numpy as np

from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def gaussian_wavepacket(
    x: np.ndarray,
    x0: float,
    sigma: float,
    k0: float = 0.0,
    units: UnitSystem = DIMENSIONLESS,
    spacing: float | None = None,
) -> np.ndarray:
    r"""Gaussian packet with position spread ``sigma`` and mean wavenumber ``k0``.

    .. math:: \psi(x) = (2\pi\sigma^2)^{-1/4}\,
              \exp\!\Big[-\frac{(x-x_0)^2}{4\sigma^2} + i k_0 (x-x_0)\Big],

    so that :math:`\langle x\rangle=x_0`, :math:`\Delta x=\sigma` and
    :math:`\langle p\rangle=\hbar k_0`. If ``spacing`` is given the array is rescaled so that
    :math:`\sum|\psi|^2 h = 1` exactly on the grid (the continuum normalisation is already 1 up to
    exponentially small terms when the packet sits well inside the box).
    """
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    del units  # the packet is defined by wavenumber, so hbar and m do not enter
    y = np.asarray(x, dtype=float) - x0
    psi = (2.0 * np.pi * sigma**2) ** -0.25 * np.exp(-(y**2) / (4.0 * sigma**2) + 1j * k0 * y)
    if spacing is not None:
        psi = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * spacing)
    return psi
