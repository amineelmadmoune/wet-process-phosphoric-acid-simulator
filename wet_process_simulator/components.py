"""Chemical components, formula parsing and molecular weights.

All process calculations use kmol/h and kg/h.  A component's elemental
composition is derived from its formula; a user-supplied molecular weight is
validated against the formula-derived value rather than silently accepted.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Mapping, Optional

# IUPAC conventional atomic weights (abridged); kg/kmol == g/mol.
ATOMIC_WEIGHTS: Dict[str, float] = {
    "H": 1.008, "He": 4.002602, "B": 10.81, "C": 12.011, "N": 14.007,
    "O": 15.999, "F": 18.998403163, "Na": 22.98976928, "Mg": 24.305,
    "Al": 26.9815385, "Si": 28.085, "P": 30.973761998, "S": 32.06,
    "Cl": 35.45, "K": 39.0983, "Ca": 40.078, "Ti": 47.867,
    "Cr": 51.9961, "Mn": 54.938044, "Fe": 55.845, "Co": 58.933194,
    "Ni": 58.6934, "Cu": 63.546, "Zn": 65.38, "As": 74.921595,
    "Se": 78.971, "Sr": 87.62, "Cd": 112.414, "Ba": 137.327,
    "Pb": 207.2, "U": 238.02891,
}


class FormulaError(ValueError):
    """Raised when a molecular formula cannot be parsed."""


def parse_formula(formula: str) -> Dict[str, float]:
    """Parse a formula into element counts.

    Supports parentheses, nested groups and hydrate dots, e.g. ``Ca5(PO4)3F``
    and ``CaSO4·2H2O``.  A leading coefficient after a dot multiplies the
    following unit ("2H2O" -> H4O2).  A leading coefficient on the first
    segment is also accepted.
    """
    if not formula or not str(formula).strip():
        raise FormulaError("Empty formula.")
    text = str(formula).strip().replace(" ", "").replace("·", ".").replace("*", ".")
    text = text.replace("[", "(").replace("]", ")")
    parts = [p for p in text.split(".") if p]
    if not parts:
        raise FormulaError(f"Invalid formula: {formula!r}")
    totals: Dict[str, float] = {}

    def add(counts: Mapping[str, float], factor: float) -> None:
        for el, n in counts.items():
            totals[el] = totals.get(el, 0.0) + n * factor

    def parse_group(s: str, pos: int, stop: Optional[str]) -> tuple[Dict[str, float], int]:
        counts: Dict[str, float] = {}
        n = len(s)
        while pos < n:
            ch = s[pos]
            if ch == stop:
                return counts, pos + 1
            if ch == "(":
                sub, pos = parse_group(s, pos + 1, ")")
                start = pos
                while pos < n and s[pos].isdigit():
                    pos += 1
                mult = float(s[start:pos]) if pos > start else 1.0
                for el, v in sub.items():
                    counts[el] = counts.get(el, 0.0) + v * mult
                continue
            if ch.isupper():
                start = pos
                pos += 1
                while pos < n and s[pos].islower():
                    pos += 1
                el = s[start:pos]
                if el not in ATOMIC_WEIGHTS:
                    raise FormulaError(f"Unknown element {el!r} in formula {formula!r}")
                start_num = pos
                while pos < n and (s[pos].isdigit() or s[pos] == "_"):
                    pos += 1
                token = s[start_num:pos].replace("_", ".")
                mult = float(token) if token else 1.0
                counts[el] = counts.get(el, 0.0) + mult
                continue
            raise FormulaError(f"Unexpected character {ch!r} in formula {formula!r} at position {pos}")
        if stop is not None:
            raise FormulaError(f"Missing closing {stop!r} in formula {formula!r}")
        return counts, pos

    for part in parts:
        pos = 0
        start = 0
        while pos < len(part) and (part[pos].isdigit() or part[pos] == "_"):
            pos += 1
        coeff = float(part[:pos].replace("_", ".")) if pos > 0 else 1.0
        sub, end = parse_group(part, pos, None)
        if end != len(part):
            raise FormulaError(f"Could not parse formula {formula!r}")
        add(sub, coeff)
    return totals


def molecular_weight_from_formula(formula: str) -> float:
    """Formula weight in kg/kmol (numerically g/mol)."""
    return sum(ATOMIC_WEIGHTS[el] * n for el, n in parse_formula(formula).items())


@dataclass
class Component:
    """A tracked chemical component or pseudo-component."""

    key: str
    name: str
    formula: Optional[str]
    mw: float
    phase: str = "solid"              # solid | liquid | gas
    role: str = "inert_solid"         # reactive | inert_solid | impurity | dissolved | gas | accounting
    hf298_kj_mol: Optional[float] = None   # standard enthalpy of formation, kJ/mol
    cp_kj_kg_k: Optional[float] = None     # optional specific heat, kJ/(kg K)
    description: str = ""
    source: str = ""
    is_custom: bool = False
    elements: Dict[str, float] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.key = self.key.strip().lower().replace(" ", "_")
        if self.formula:
            self.elements = parse_formula(self.formula)
            # Built-in molar masses are always derived from the formula and
            # the same atomic-weight table used for elemental balances.  Using
            # rounded literature MWs instead would open the mass balance by a
            # few kg/h on industrial-scale flows.
            if not self.is_custom:
                self.mw = molecular_weight_from_formula(self.formula)
        else:
            self.elements = {}

    @property
    def molar_mass(self) -> float:
        return float(self.mw)

    def mass_fraction(self, element: str) -> float:
        """Mass fraction of an element in this component."""
        if not self.elements or self.mw <= 0:
            return 0.0
        return self.elements.get(element, 0.0) * ATOMIC_WEIGHTS[element] / self.mw


@dataclass(frozen=True)
class CustomComponentSpec:
    key: str
    name: str
    formula: Optional[str] = None
    mw: Optional[float] = None
    phase: str = "solid"
    role: str = "inert_solid"
    liquid_fraction: float = 0.0
    description: str = "User-defined component (non-reactive unless a built-in reaction exists)."

    def to_dict(self) -> dict:
        return {
            "key": self.key, "name": self.name, "formula": self.formula,
            "mw": self.mw, "phase": self.phase, "role": self.role,
            "liquid_fraction": self.liquid_fraction, "description": self.description,
        }


class ComponentRegistry:
    """Ordered collection of components keyed by lower-case identifier."""

    def __init__(self, components: Optional[List[Component]] = None) -> None:
        self._components: Dict[str, Component] = {}
        for comp in components or []:
            self.add(comp)

    def add(self, comp: Component) -> None:
        if comp.key in self._components:
            raise ValueError(f"Component {comp.key!r} is already registered.")
        if comp.mw <= 0:
            raise ValueError(f"Component {comp.key!r} must have a positive molar mass.")
        self._components[comp.key] = comp

    def __contains__(self, key: str) -> bool:
        return key in self._components

    def __getitem__(self, key: str) -> Component:
        return self._components[key]

    def get(self, key: str) -> Optional[Component]:
        return self._components.get(key)

    def keys(self):
        return self._components.keys()

    def values(self):
        return self._components.values()

    def items(self):
        return self._components.items()

    def to_list(self) -> List[Component]:
        return list(self._components.values())

    def mw(self, key: str) -> float:
        return self._components[key].mw

    def add_custom(self, spec: CustomComponentSpec) -> Component:
        key = spec.key.strip().lower().replace(" ", "_")
        if not key:
            raise ValueError("Custom component needs a key.")
        if key in self._components:
            raise ValueError(f"Component {key!r} already exists; use a different key or edit it instead.")
        if spec.phase not in {"solid", "liquid", "gas"}:
            raise ValueError("Custom component phase must be solid, liquid or gas.")
        allowed_roles = {"inert_solid", "impurity", "dissolved", "gas"}
        if spec.role not in allowed_roles:
            raise ValueError(
                "Custom components cannot be made reactive here. Allowed roles: "
                + ", ".join(sorted(allowed_roles))
                + ". Built-in reactions only use built-in components."
            )
        formula = spec.formula.strip() if spec.formula else None
        mw_formula = None
        elements: Dict[str, float] = {}
        if formula:
            elements = parse_formula(formula)
            mw_formula = molecular_weight_from_formula(formula)
            if spec.mw is not None and mw_formula > 0 and abs(spec.mw - mw_formula) / mw_formula > 0.01:
                raise ValueError(
                    f"Custom component {key!r}: supplied MW {spec.mw:.3f} differs from formula "
                    f"weight {mw_formula:.3f} by more than 1%. Correct the formula or MW."
                )
        if mw_formula is not None:
            mw = mw_formula
        elif spec.mw is not None and spec.mw > 0:
            mw = float(spec.mw)
        else:
            raise ValueError(f"Custom component {key!r} needs a molecular formula, a molecular weight, or both.")
        comp = Component(
            key=key, name=spec.name or key, formula=formula, mw=mw, phase=spec.phase,
            role=spec.role, hf298_kj_mol=None, description=spec.description,
            source="User-defined", is_custom=True, elements=elements,
        )
        self.add(comp)
        return comp

    def validate_reaction_elements(self, stoich: Mapping[str, float]) -> Dict[str, float]:
        """Return elemental residual (products minus reactants) for a reaction."""
        residual: Dict[str, float] = {}
        for key, nu in stoich.items():
            comp = self[key]
            for el, n in comp.elements.items():
                residual[el] = residual.get(el, 0.0) + nu * n
        return {el: v for el, v in residual.items() if abs(v) > 1e-9}


# Standard formation enthalpies at 298.15 K, kJ/mol.  Values and provenance
# are documented in docs/DATA_PROVENANCE.md.
_BUILTINS: List[Component] = [
    Component("fluorapatite", "Fluorapatite", "Ca5(PO4)3F", 504.30, "solid", "reactive",
              -6872.0, None, "Phosphate mineral attacked by sulfuric acid.",
              "DeltaHf per Ca5 unit from Robie & Hemingway (1995) Ca10 value -13744 kJ/mol (USGS Bulletin 2131; via DWSIM component data)."),
    Component("calcite", "Calcite", "CaCO3", 100.086, "solid", "reactive",
              -1207.6, None, "Carbonate gangue; consumes acid and releases CO2.",
              "NIST/CRC standard formation enthalpy."),
    Component("silica", "Silica", "SiO2", 60.083, "solid", "reactive",
              -910.7, None, "Reactive silica; consumes HF to form SiF4.",
              "NIST/CRC (quartz) standard formation enthalpy."),
    Component("h2so4", "Sulfuric acid", "H2SO4", 98.078, "liquid", "reactive",
              -814.0, None, "Attack acid.", "NIST/CRC pure liquid standard formation enthalpy."),
    Component("water", "Water", "H2O", 18.015, "liquid", "reactive",
              -285.83, 4.18, "Process water and crystal water source.", "NIST/CRC liquid standard formation enthalpy."),
    Component("h3po4", "Phosphoric acid", "H3PO4", 97.994, "liquid", "reactive",
              -1288.3, None, "Product acid in aqueous solution.", "NBS 1982 aqueous standard formation enthalpy."),
    Component("gypsum", "Gypsum (dihydrate)", "CaSO4·2H2O", 172.166, "solid", "reactive",
              -2022.6, None, "Calcium sulfate dihydrate product.", "NIST/CRC standard formation enthalpy."),
    Component("caf2", "Calcium fluoride", "CaF2", 78.075, "solid", "reactive",
              -1219.6, None, "Fluorine retained in cake as CaF2 (also inert feed fluorite).",
              "NIST/CRC standard formation enthalpy."),
    Component("hf", "Hydrogen fluoride (aqueous)", "HF", 20.006, "liquid", "reactive",
              -332.63, None, "Dissolved fluoride species in acid liquor.", "NBS 1982 HF(aq) standard formation enthalpy."),
    Component("hf_gas", "Hydrogen fluoride (gas)", "HF", 20.006, "gas", "gas",
              -273.3, None, "Gaseous HF slip when silica is insufficient or SiF4 fraction < 1.",
              "NIST/CRC gas standard formation enthalpy."),
    Component("sif4", "Silicon tetrafluoride", "SiF4", 104.078, "gas", "gas",
              -1615.0, None, "Gaseous silicon tetrafluoride.", "NIST/CRC gas standard formation enthalpy."),
    Component("co2", "Carbon dioxide", "CO2", 44.009, "gas", "gas",
              -393.51, None, "Carbon dioxide released by calcite attack.", "NIST/CRC gas standard formation enthalpy."),
    Component("p2o5_cocryst", "P2O5 (co-crystallized, accounting)", "P2O5", 141.944, "solid", "accounting",
              -1719.11, None,
              "P2O5-equivalent accounting species for co-crystallized phosphorus in gypsum. "
              "DeltaHf is set equal to 2*H3PO4(aq) - 3*H2O(l) so dehydration carries zero enthalpy; see docs/ASSUMPTIONS_AND_LIMITATIONS.md.",
              "Accounting convention; not a thermodynamic solid-phase model."),
    Component("mgo", "Magnesium oxide", "MgO", 40.304, "solid", "impurity",
              -601.6, None, "Rock impurity; distributed by user-specified fraction. No reaction assumed.",
              "Formation enthalpy reference only; no impurity reaction in network."),
    Component("fe2o3", "Iron(III) oxide", "Fe2O3", 159.687, "solid", "impurity",
              -824.2, None, "Rock impurity; distributed by user-specified fraction. No reaction assumed.",
              "Formation enthalpy reference only; no impurity reaction in network."),
    Component("al2o3", "Aluminium oxide", "Al2O3", 101.960, "solid", "impurity",
              -1675.7, None, "Rock impurity; distributed by user-specified fraction. No reaction assumed.",
              "Formation enthalpy reference only; no impurity reaction in network."),
    Component("cao", "Calcium oxide", "CaO", 56.077, "solid", "impurity",
              -635.1, None, "Rock impurity; distributed by user-specified fraction. No reaction assumed.",
              "Formation enthalpy reference only; no impurity reaction in network."),
]


def build_registry(customs: Optional[List[CustomComponentSpec]] = None) -> ComponentRegistry:
    """Return a fresh registry with all built-in components and optional customs."""
    reg = ComponentRegistry([Component(**{**c.__dict__}) for c in _BUILTINS])
    for spec in customs or []:
        reg.add_custom(spec)
    return reg


# Keys used by the built-in reaction network and liquid handling.
LIQUID_KEYS = ("water", "h2so4", "h3po4", "hf")
GAS_KEYS = ("co2", "sif4", "hf_gas")
SOLID_REACTIVE_KEYS = ("fluorapatite", "calcite", "silica", "gypsum", "caf2", "p2o5_cocryst")
