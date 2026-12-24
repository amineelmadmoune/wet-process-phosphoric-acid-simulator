"""Stream bookkeeping helpers (kmol/h and kg/h)."""

from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Mapping, Optional

from .components import ATOMIC_WEIGHTS, ComponentRegistry

EPS = 1e-12


@dataclass
class Stream:
    name: str
    description: str
    temperature_c: float
    pressure_bar: float
    phase: str
    category: str                      # feed | internal | product
    from_unit: str = ""
    to_unit: str = ""
    moles_kmol_h: Dict[str, float] = field(default_factory=dict)
    registry: Optional[ComponentRegistry] = field(default=None, repr=False, compare=False)

    def copy(self) -> "Stream":
        return Stream(
            name=self.name, description=self.description, temperature_c=self.temperature_c,
            pressure_bar=self.pressure_bar, phase=self.phase, category=self.category,
            from_unit=self.from_unit, to_unit=self.to_unit,
            moles_kmol_h=dict(self.moles_kmol_h), registry=self.registry,
        )

    def mass_kg_h(self, component: Optional[str] = None) -> float:
        if self.registry is None:
            raise ValueError("Stream has no registry; cannot convert moles to mass.")
        if component is not None:
            return self.moles_kmol_h.get(component, 0.0) * self.registry.mw(component)
        return sum(max(0.0, n) * self.registry.mw(k) for k, n in self.moles_kmol_h.items())

    def total_kmol_h(self) -> float:
        return sum(self.moles_kmol_h.values())

    def mass_dict(self) -> Dict[str, float]:
        if self.registry is None:
            raise ValueError("Stream has no registry.")
        return {k: self.moles_kmol_h.get(k, 0.0) * self.registry.mw(k) for k in self.registry.keys()}

    def mass_fractions(self) -> Dict[str, float]:
        masses = self.mass_dict()
        total = sum(m for m in masses.values() if m > EPS)
        if total <= EPS:
            return {k: 0.0 for k in masses}
        return {k: (max(0.0, m) / total if m > EPS else 0.0) for k, m in masses.items()}

    def clean(self, threshold: float = 1e-12) -> "Stream":
        self.moles_kmol_h = {k: v for k, v in self.moles_kmol_h.items() if abs(v) > threshold}
        return self

    def component_mass_fraction(self, component: str) -> float:
        return self.mass_fractions().get(component, 0.0)

    def element_kmol_h(self, elements: Iterable[str]) -> Dict[str, float]:
        if self.registry is None:
            raise ValueError("Stream has no registry.")
        result = {el: 0.0 for el in elements}
        for key, n in self.moles_kmol_h.items():
            comp = self.registry[key]
            for el in result:
                result[el] += n * comp.elements.get(el, 0.0)
        return result

    def with_conditions(self, temperature_c: float, pressure_bar: float, phase: Optional[str] = None,
                        name: Optional[str] = None) -> "Stream":
        s = self.copy()
        s.temperature_c = temperature_c
        s.pressure_bar = pressure_bar
        if phase is not None:
            s.phase = phase
        if name is not None:
            s.name = name
        return s


def empty_stream(name: str, description: str, temperature_c: float, pressure_bar: float, phase: str,
                 category: str, from_unit: str, to_unit: str, registry: ComponentRegistry) -> Stream:
    return Stream(
        name=name, description=description, temperature_c=temperature_c, pressure_bar=pressure_bar,
        phase=phase, category=category, from_unit=from_unit, to_unit=to_unit,
        moles_kmol_h={k: 0.0 for k in registry.keys()}, registry=registry,
    )


def add_streams(base: Stream, *others: Stream, registry: Optional[ComponentRegistry] = None) -> Stream:
    """Return a new Stream equal to the mole-flow sum (conditions from ``base``)."""
    reg = registry or base.registry
    out = base.copy()
    out.moles_kmol_h = {k: out.moles_kmol_h.get(k, 0.0) for k in reg.keys()}
    for other in others:
        for k in reg.keys():
            out.moles_kmol_h[k] = out.moles_kmol_h.get(k, 0.0) + other.moles_kmol_h.get(k, 0.0)
    return out


def subtract_streams(a: Stream, b: Stream, registry: Optional[ComponentRegistry] = None) -> Stream:
    reg = registry or a.registry
    out = a.copy()
    out.moles_kmol_h = {k: a.moles_kmol_h.get(k, 0.0) - b.moles_kmol_h.get(k, 0.0) for k in reg.keys()}
    return out


def scale_stream(s: Stream, factor: float, registry: Optional[ComponentRegistry] = None) -> Stream:
    reg = registry or s.registry
    out = s.copy()
    out.moles_kmol_h = {k: s.moles_kmol_h.get(k, 0.0) * factor for k in reg.keys()}
    return out


def stream_from_mass_dict(name: str, description: str, mass_kg_h: Mapping[str, float], registry: ComponentRegistry,
                          temperature_c: float, pressure_bar: float, phase: str, category: str = "internal",
                          from_unit: str = "", to_unit: str = "") -> Stream:
    moles = {k: float(mass_kg_h.get(k, 0.0)) / registry.mw(k) for k in registry.keys()}
    return Stream(name=name, description=description, temperature_c=temperature_c, pressure_bar=pressure_bar,
                  phase=phase, category=category, from_unit=from_unit, to_unit=to_unit,
                  moles_kmol_h=moles, registry=registry)


def stream_mass_closure(a_in: Iterable[Stream], a_out: Iterable[Stream]) -> Dict[str, float]:
    """Mass closure for a collection of streams (kg/h and percent)."""
    mass_in = sum(s.mass_kg_h() for s in a_in)
    mass_out = sum(s.mass_kg_h() for s in a_out)
    err = mass_out - mass_in
    pct = 100.0 * err / mass_in if abs(mass_in) > EPS else 0.0
    return {"in_kg_h": mass_in, "out_kg_h": mass_out, "error_kg_h": err, "error_pct": pct}
