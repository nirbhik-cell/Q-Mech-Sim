"""Time evolution of one-dimensional wavefunctions: propagators, diagnostics, exact references."""

from quantum_mechanics.dynamics.analytic import (
    classical_driven_oscillator,
    coherent_state,
    free_gaussian,
    free_gaussian_width,
    well_revival_time,
)
from quantum_mechanics.dynamics.evolution import Trajectory, evolve, fidelity, l2_distance
from quantum_mechanics.dynamics.propagators import (
    CrankNicolson,
    Propagator,
    RungeKutta4,
    SpectralPropagator,
    SplitOperator,
)
from quantum_mechanics.dynamics.states import gaussian_wavepacket

__all__ = [
    "CrankNicolson",
    "Propagator",
    "RungeKutta4",
    "SpectralPropagator",
    "SplitOperator",
    "Trajectory",
    "classical_driven_oscillator",
    "coherent_state",
    "evolve",
    "fidelity",
    "free_gaussian",
    "free_gaussian_width",
    "gaussian_wavepacket",
    "l2_distance",
    "well_revival_time",
]
