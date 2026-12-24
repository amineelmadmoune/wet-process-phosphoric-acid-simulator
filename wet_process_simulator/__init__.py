"""Wet-process phosphoric acid (dihydrate route) simulator.

All flows are computed from user inputs and model equations.  Fundamental
stoichiometry and element conservation are kept separate from user-specified
conversion, loss, split, filtration and heat-transfer parameters.
"""

from .components import ATOMIC_WEIGHTS, Component, ComponentRegistry, build_registry

__all__ = ["ATOMIC_WEIGHTS", "Component", "ComponentRegistry", "build_registry"]
__version__ = "1.0.0"
