"""Unit systems.

Every solver takes an explicit :class:`UnitSystem`, so dimensional and dimensionless quantities
are never mixed silently.

* ``DIMENSIONLESS``: hbar = m = 1. Lengths, energies and times are pure numbers measured in
  whatever unit the user picks for length (energy unit = hbar^2 / (m * length_unit^2)).
* ``si(mass)``: hbar in J s, mass in kg, lengths in m, energies in J.

Convert SI energies to electron-volts with :func:`quantum_mechanics.constants.JOULE_PER_EV`.
"""

from __future__ import annotations

from dataclasses import dataclass

from quantum_mechanics.constants import ELECTRON_MASS, HBAR


@dataclass(frozen=True)
class UnitSystem:
    """Values of hbar and the particle mass in the unit system in use."""

    name: str
    hbar: float
    mass: float

    def __post_init__(self) -> None:
        if self.hbar <= 0 or self.mass <= 0:
            raise ValueError("hbar and mass must be positive")

    @property
    def kinetic_prefactor(self) -> float:
        """hbar^2 / (2 m), the coefficient of -d^2/dx^2 in the kinetic energy."""
        return self.hbar**2 / (2.0 * self.mass)


DIMENSIONLESS = UnitSystem(name="dimensionless (hbar = m = 1)", hbar=1.0, mass=1.0)


def si(mass: float = ELECTRON_MASS) -> UnitSystem:
    """SI units for a particle of the given mass (default: electron)."""
    return UnitSystem(name=f"SI (m = {mass:.4e} kg)", hbar=HBAR, mass=mass)
