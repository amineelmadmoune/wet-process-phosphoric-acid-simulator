"""Scenario inputs, defaults, validation and JSON (de)serialization."""

from __future__ import annotations

import copy
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from .components import CustomComponentSpec, build_registry

ROCK = "rock"
ACID = "sulfuric_acid"
WASH = "wash_water"
FEED_KINDS = (ROCK, ACID, WASH)
KG_PER_DAY = 24_000.0


class ValidationError(ValueError):
    """Raised when a scenario fails input validation."""


@dataclass
class FeedComponent:
    component: str
    wt_percent: float
    liquid_fraction: Optional[float] = None
    note: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "FeedComponent":
        return cls(
            component=str(d["component"]).strip().lower(),
            wt_percent=float(d["wt_percent"]),
            liquid_fraction=None if d.get("liquid_fraction") is None else float(d["liquid_fraction"]),
            note=str(d.get("note", "")),
        )


@dataclass
class Feed:
    name: str
    kind: str
    total_kg_per_h: float
    temperature_c: float
    pressure_bar: float
    phase: str
    cp_kj_kg_k: float
    components: List[FeedComponent] = field(default_factory=list)
    enabled: bool = True
    note: str = ""

    def to_dict(self) -> dict:
        d = asdict(self)
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "Feed":
        return cls(
            name=str(d.get("name", d.get("kind", "feed"))),
            kind=str(d.get("kind", ROCK)).strip().lower(),
            total_kg_per_h=float(d["total_kg_per_h"]),
            temperature_c=float(d.get("temperature_c", 25.0)),
            pressure_bar=float(d.get("pressure_bar", 1.01325)),
            phase=str(d.get("phase", "solid")).strip().lower(),
            cp_kj_kg_k=float(d.get("cp_kj_kg_k", 1.0)),
            components=[FeedComponent.from_dict(c) for c in d.get("components", [])],
            enabled=bool(d.get("enabled", True)),
            note=str(d.get("note", "")),
        )


@dataclass
class OperatingConditions:
    # Attack / digestion / flash
    reactor_temperature_c: float = 75.0
    flash_temperature_c: float = 75.0
    flash_pressure_bar: float = 0.385
    flash_temperature_mode: str = "temperature"   # temperature | pressure
    attack_efficiency: float = 0.99
    calcite_conversion: float = 1.0
    cocrystallized_p2o5_fraction_of_attacked: float = 0.03
    fluorine_to_gas: float = 0.07
    fluorine_to_cake: float = 0.43
    sif4_fraction_of_gas_fluorine: float = 1.0
    sulfate_excess_fraction: float = 0.025
    acid_flow_mode: str = "target_sulfate_excess"   # target_sulfate_excess | fixed_feed
    residence_time_h: float = 6.0
    slurry_solids_target_wt_fraction: float = 0.48
    slurry_density_kg_m3: Optional[float] = None
    # Filtration / cake
    cake_liquor_ratio_kg_per_kg: float = 0.40
    # Countercurrent washing
    wash_stages: int = 3
    wash_stage_efficiency: float = 1.0
    wash_mode: str = "target_soluble_loss"   # target_soluble_loss | fixed_wash_flow
    target_soluble_p2o5_loss_fraction: float = 0.019

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "OperatingConditions":
        base = asdict(cls())
        base.update(d or {})
        return cls(**base)


@dataclass
class EnergyConfig:
    h3po4_solution_heat_kj_per_kg: float = 143.0
    h2so4_dilution_heat_kj_per_kg: float = -22.7
    heat_loss_kw: float = 0.0
    latent_heat_override_kj_per_kg: Optional[float] = None
    extra_heat_kw: float = 0.0
    slurry_cp_kj_kg_k: float = 2.8
    notes: str = (
        "Solution/dilution heats are lumped 298.15 K NBS-1982-type values consistent "
        "with the reference (3.5 MW H3PO4, -1.1 MW H2SO4); replace with plant data when available."
    )

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "EnergyConfig":
        base = asdict(cls())
        base.update(d or {})
        return cls(**base)


@dataclass
class FilterConfig:
    enabled: bool = False
    filter_type: str = "tilting_pan"
    specific_resistance_m_per_kg: float = 1.44e8
    medium_resistance_per_m: float = 1.0e9
    pressure_drop_pa: float = 49_102.7
    cycle_s: float = 180.0
    form_fraction: float = 0.10
    wash_fraction: float = 0.45
    dry_fraction: float = 0.45
    filtrate_density_kg_m3: float = 1320.0
    filtrate_viscosity_pa_s: float = 3.95e-3
    wash_viscosity_pa_s: Optional[float] = None

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "FilterConfig":
        base = asdict(cls())
        base.update(d or {})
        return cls(**base)


@dataclass
class Scenario:
    name: str = "WPPA dihydrate scenario"
    description: str = ""
    feeds: List[Feed] = field(default_factory=list)
    conditions: OperatingConditions = field(default_factory=OperatingConditions)
    energy: EnergyConfig = field(default_factory=EnergyConfig)
    filter: FilterConfig = field(default_factory=FilterConfig)
    impurity_distribution: Dict[str, float] = field(default_factory=dict)
    custom_components: List[CustomComponentSpec] = field(default_factory=list)
    schema_version: str = "1.0"

    def copy(self) -> "Scenario":
        return copy.deepcopy(self)

    def to_dict(self) -> dict:
        return {
            "schema_version": self.schema_version,
            "name": self.name,
            "description": self.description,
            "feeds": [f.to_dict() for f in self.feeds],
            "conditions": self.conditions.to_dict(),
            "energy": self.energy.to_dict(),
            "filter": self.filter.to_dict(),
            "impurity_distribution": dict(self.impurity_distribution),
            "custom_components": [c.to_dict() for c in self.custom_components],
        }

    @classmethod
    def from_dict(cls, d: dict) -> "Scenario":
        customs = []
        for c in d.get("custom_components", []):
            if isinstance(c, CustomComponentSpec):
                customs.append(c)
            else:
                customs.append(CustomComponentSpec(**c))
        return cls(
            name=str(d.get("name", "WPPA dihydrate scenario")),
            description=str(d.get("description", "")),
            feeds=[Feed.from_dict(f) for f in d.get("feeds", [])],
            conditions=OperatingConditions.from_dict(d.get("conditions", {})),
            energy=EnergyConfig.from_dict(d.get("energy", {})),
            filter=FilterConfig.from_dict(d.get("filter", {})),
            impurity_distribution={str(k).lower(): float(v) for k, v in d.get("impurity_distribution", {}).items()},
            custom_components=customs,
            schema_version=str(d.get("schema_version", "1.0")),
        )

    def save_json(self, path: str | Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=2), encoding="utf-8")
        return path

    @classmethod
    def load_json(cls, path: str | Path) -> "Scenario":
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def reference_scenario() -> Scenario:
    """MaximaLabs dihydrate reference case (with clearly identified assumptions)."""
    feeds = [
        Feed(
            name="Phosphate rock", kind=ROCK, total_kg_per_h=4830.0 * 1000.0 / 24.0,
            temperature_c=25.0, pressure_bar=1.01325, phase="solid", cp_kj_kg_k=0.90,
            components=[
                FeedComponent("fluorapatite", 78.0),
                FeedComponent("calcite", 13.0),
                FeedComponent("silica", 9.0),
            ],
            note="4,830 t/d; 78/13/9 wt% fluorapatite/calcite/silica.",
        ),
        Feed(
            name="Sulfuric acid (98 wt%)", kind=ACID, total_kg_per_h=4285.714 * 1000.0 / 24.0,
            temperature_c=25.0, pressure_bar=1.01325, phase="liquid", cp_kj_kg_k=1.40,
            components=[FeedComponent("h2so4", 98.0), FeedComponent("water", 2.0)],
            note="Flow is rescaled by the target 2.5% sulfate-excess mode; this is the initial estimate.",
        ),
        Feed(
            name="Wash water", kind=WASH, total_kg_per_h=8000.0 * 1000.0 / 24.0,
            temperature_c=25.0, pressure_bar=1.01325, phase="liquid", cp_kj_kg_k=4.18,
            components=[FeedComponent("water", 100.0)],
            note="Flow is solved to meet the 1.9% feed-basis water-soluble P2O5 loss; this is a scaling/initial value.",
        ),
    ]
    conditions = OperatingConditions(
        reactor_temperature_c=75.0, flash_temperature_c=75.0, flash_pressure_bar=0.385,
        flash_temperature_mode="temperature", attack_efficiency=0.99, calcite_conversion=1.0,
        cocrystallized_p2o5_fraction_of_attacked=0.03,
        fluorine_to_gas=0.07, fluorine_to_cake=0.43, sif4_fraction_of_gas_fluorine=1.0,
        sulfate_excess_fraction=0.025, acid_flow_mode="target_sulfate_excess",
        residence_time_h=6.0, slurry_solids_target_wt_fraction=0.48,
        cake_liquor_ratio_kg_per_kg=0.40, wash_stages=3, wash_stage_efficiency=1.0,
        wash_mode="target_soluble_loss", target_soluble_p2o5_loss_fraction=0.019,
    )
    filter_cfg = FilterConfig(
        enabled=True, filter_type="tilting_pan", specific_resistance_m_per_kg=1.44e8,
        medium_resistance_per_m=1.0e9, pressure_drop_pa=49_102.7, cycle_s=180.0,
        form_fraction=0.10, wash_fraction=0.45, dry_fraction=0.45,
        filtrate_density_kg_m3=1320.0, filtrate_viscosity_pa_s=3.95e-3,
    )
    return Scenario(
        name="Reference case: MaximaLabs 1,500 t/d P2O5 DH line",
        description=(
            "Calibration/reference case reconstructed from public MaximaLabs documentation. "
            "Feed temperatures, wash-water flow, cake liquor ratio and filtrate density are "
            "documented assumptions because the public reference omits them."
        ),
        feeds=feeds, conditions=conditions, energy=EnergyConfig(), filter=filter_cfg,
    )


def validate_scenario(scenario: Scenario) -> Tuple[List[str], List[str]]:
    """Validate inputs; return (warnings, errors)."""
    warnings: List[str] = []
    errors: List[str] = []
    try:
        registry = build_registry(scenario.custom_components)
    except Exception as exc:  # noqa: BLE001
        return [], [f"Custom component error: {exc}"]

    c = scenario.conditions
    e = scenario.energy
    f = scenario.filter
    active = [feed for feed in scenario.feeds if feed.enabled]
    if not active:
        errors.append("At least one enabled feed is required.")
    kinds_present = {feed.kind for feed in active}
    for kind in FEED_KINDS:
        if kind not in kinds_present:
            errors.append(f"Missing required feed kind {kind!r}. Need rock, sulfuric_acid and wash_water feeds.")
    for feed in scenario.feeds:
        if feed.kind not in FEED_KINDS:
            errors.append(f"Feed {feed.name!r}: unknown kind {feed.kind!r}; allowed: {', '.join(FEED_KINDS)}.")
        if not feed.enabled:
            continue
        if feed.total_kg_per_h <= 0:
            errors.append(f"Feed {feed.name!r}: total flow must be > 0 kg/h.")
        if feed.pressure_bar <= 0:
            errors.append(f"Feed {feed.name!r}: pressure must be > 0 bar.")
        if feed.temperature_c <= -50 or feed.temperature_c > 500:
            errors.append(f"Feed {feed.name!r}: temperature {feed.temperature_c} C is outside the supported range.")
        if feed.phase not in {"solid", "liquid", "gas"}:
            errors.append(f"Feed {feed.name!r}: phase must be solid, liquid or gas.")
        if feed.cp_kj_kg_k <= 0:
            errors.append(f"Feed {feed.name!r}: heat capacity must be > 0 kJ/(kg K).")
        if not feed.components:
            errors.append(f"Feed {feed.name!r}: at least one component is required.")
            continue
        seen = set()
        total = 0.0
        for fc in feed.components:
            key = fc.component.strip().lower()
            if key not in registry:
                errors.append(
                    f"Feed {feed.name!r}: component {key!r} is not registered. Add it as a custom component first."
                )
                continue
            if key in seen:
                errors.append(f"Feed {feed.name!r}: component {key!r} appears more than once.")
            seen.add(key)
            if fc.wt_percent < 0:
                errors.append(f"Feed {feed.name!r}: negative wt% for {key!r}.")
            total += fc.wt_percent
            if fc.liquid_fraction is not None and not (0.0 <= fc.liquid_fraction <= 1.0):
                errors.append(f"Feed {feed.name!r}: liquid_fraction for {key!r} must be between 0 and 1.")
            comp = registry.get(key)
            if comp is not None and comp.phase == "gas" and fc.wt_percent > 0:
                if key not in {"co2"}:
                    errors.append(f"Feed {feed.name!r}: gas component {key!r} is not supported in feeds (CO2 only).")
        if feed.components and abs(total - 100.0) > 0.01:
            errors.append(f"Feed {feed.name!r}: compositions sum to {total:.4f} wt%, not 100.00 wt%.")
        elif feed.components and abs(total - 100.0) > 1e-9:
            warnings.append(f"Feed {feed.name!r}: compositions sum to {total:.6f} wt%; normalized to 100%.")
        if feed.kind == WASH:
            for fc in feed.components:
                key = fc.component.strip().lower()
                comp = registry.get(key)
                if comp is not None and fc.wt_percent > 0 and comp.phase == "solid":
                    errors.append(f"Wash feed {feed.name!r}: solid component {key!r} is not allowed; wash is liquid only.")
                if fc.wt_percent > 0 and key in {"h2so4", "h3po4", "hf"}:
                    errors.append(
                        f"Wash feed {feed.name!r}: acid component {key!r} is not supported because weak-acid wash recycle "
                        "would change the acid-feed sizing balance. Use water plus optional neutral dissolved species."
                    )
                if fc.wt_percent > 0 and comp is not None and comp.elements.get("P", 0.0) > 0:
                    errors.append(
                        f"Wash feed {feed.name!r}: P-bearing component {key!r} is not supported; the P2O5 recovery "
                        "basis assumes phosphorus enters only with the rock/acid feed."
                    )
        if feed.kind == ACID and len(feed.components) > 0:
            h2so4_pct = sum(fc.wt_percent for fc in feed.components if fc.component.lower() == "h2so4")
            if h2so4_pct <= 0:
                errors.append(f"Acid feed {feed.name!r}: must contain H2SO4.")
        if feed.kind == ROCK and len(feed.components) > 0:
            ap_pct = sum(fc.wt_percent for fc in feed.components if fc.component.lower() == "fluorapatite")
            if ap_pct <= 0 and c.acid_flow_mode == "target_sulfate_excess":
                errors.append(f"Rock feed {feed.name!r}: must contain fluorapatite for the dihydrate reaction model.")

    # Operating conditions
    if not (0.0 <= c.attack_efficiency <= 1.0):
        errors.append("attack_efficiency must be in [0, 1].")
    if c.attack_efficiency <= 0:
        errors.append("attack_efficiency must be > 0 for the built-in reaction network to produce acid.")
    if not (0.0 <= c.calcite_conversion <= 1.0):
        errors.append("calcite_conversion must be in [0, 1].")
    if not (0.0 <= c.cocrystallized_p2o5_fraction_of_attacked < 1.0):
        errors.append("cocrystallized_p2o5_fraction_of_attacked must be in [0, 1).")
    if c.fluorine_to_gas < 0 or c.fluorine_to_cake < 0 or c.fluorine_to_gas + c.fluorine_to_cake > 1.0000001:
        errors.append("fluorine_to_gas and fluorine_to_cake must be non-negative and sum to <= 1 (remainder stays dissolved).")
    if not (0.0 <= c.sif4_fraction_of_gas_fluorine <= 1.0):
        errors.append("sif4_fraction_of_gas_fluorine must be in [0, 1].")
    if c.acid_flow_mode not in {"target_sulfate_excess", "fixed_feed"}:
        errors.append("acid_flow_mode must be 'target_sulfate_excess' or 'fixed_feed'.")
    if c.sulfate_excess_fraction < -0.5 or c.sulfate_excess_fraction > 1.0:
        errors.append("sulfate_excess_fraction is outside the supported range [-0.5, 1.0].")
    if c.acid_flow_mode == "target_sulfate_excess" and c.sulfate_excess_fraction < 0:
        errors.append("Target sulfate_excess_fraction cannot be negative; use fixed_feed to model acid limitation.")
    if c.reactor_temperature_c <= 0 or c.flash_temperature_c <= 0:
        errors.append("Reactor and flash temperatures must be > 0 C.")
    if c.flash_temperature_c > c.reactor_temperature_c + 1e-9:
        errors.append("flash_temperature_c cannot exceed reactor_temperature_c in the simplified flash model.")
    if c.flash_temperature_mode not in {"temperature", "pressure"}:
        errors.append("flash_temperature_mode must be 'temperature' or 'pressure'.")
    if c.flash_pressure_bar <= 0:
        errors.append("flash_pressure_bar must be > 0 bar.")
    if c.residence_time_h <= 0:
        errors.append("residence_time_h must be > 0.")
    if not (0.0 < c.slurry_solids_target_wt_fraction < 1.0):
        errors.append("slurry_solids_target_wt_fraction must be in (0, 1).")
    if c.slurry_density_kg_m3 is not None and c.slurry_density_kg_m3 <= 0:
        errors.append("slurry_density_kg_m3 must be > 0 when provided.")
    if c.cake_liquor_ratio_kg_per_kg < 0:
        errors.append("cake_liquor_ratio_kg_per_kg must be >= 0.")
    if int(c.wash_stages) != c.wash_stages or c.wash_stages < 1 or c.wash_stages > 30:
        errors.append("wash_stages must be an integer between 1 and 30.")
    if not (0.0 < c.wash_stage_efficiency <= 1.0):
        errors.append("wash_stage_efficiency must be in (0, 1].")
    if c.wash_mode not in {"target_soluble_loss", "fixed_wash_flow"}:
        errors.append("wash_mode must be 'target_soluble_loss' or 'fixed_wash_flow'.")
    if c.wash_mode == "target_soluble_loss":
        if not (0.0 < c.target_soluble_p2o5_loss_fraction < 1.0):
            errors.append("target_soluble_p2o5_loss_fraction must be in (0, 1); for zero use fixed_wash_flow.")
        if c.cake_liquor_ratio_kg_per_kg <= 0:
            errors.append("target_soluble_loss mode requires cake_liquor_ratio_kg_per_kg > 0.")

    # Energy
    if e.heat_loss_kw < 0:
        errors.append("heat_loss_kw must be >= 0 (positive means heat lost).")
    if e.latent_heat_override_kj_per_kg is not None and e.latent_heat_override_kj_per_kg <= 0:
        errors.append("latent_heat_override_kj_per_kg must be > 0 when provided.")
    if e.slurry_cp_kj_kg_k <= 0:
        errors.append("slurry_cp_kj_kg_k must be > 0.")

    # Impurity distribution
    for key, frac in scenario.impurity_distribution.items():
        if key not in registry:
            errors.append(f"impurity_distribution references unknown component {key!r}.")
        if not (0.0 <= frac <= 1.0):
            errors.append(f"impurity_distribution[{key!r}] must be in [0, 1].")

    # Filter
    if f.enabled:
        if f.specific_resistance_m_per_kg <= 0 or f.medium_resistance_per_m < 0:
            errors.append("Filter resistances must be non-negative (specific resistance > 0).")
        if f.pressure_drop_pa <= 0 or f.cycle_s <= 0:
            errors.append("Filter pressure drop and cycle time must be > 0.")
        if f.form_fraction <= 0 or f.form_fraction >= 1 or f.wash_fraction < 0 or f.dry_fraction < 0:
            errors.append("Filter sector fractions must be non-negative and formation fraction in (0, 1).")
        if abs(f.form_fraction + f.wash_fraction + f.dry_fraction - 1.0) > 1e-6:
            errors.append("Filter form_fraction + wash_fraction + dry_fraction must equal 1.")
        if f.filtrate_density_kg_m3 <= 0 or f.filtrate_viscosity_pa_s <= 0:
            errors.append("Filter filtrate density and viscosity must be > 0.")
        if f.wash_viscosity_pa_s is not None and f.wash_viscosity_pa_s <= 0:
            errors.append("filter wash_viscosity_pa_s must be > 0 when provided.")
    return warnings, errors
