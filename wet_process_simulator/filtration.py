"""Gypsum filtration: cake-retention separation bookkeeping and Ruth sizing."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import List

from .inputs import FilterConfig


@dataclass
class RuthFilterResult:
    filter_type: str
    dry_solids_kg_h: float
    bulk_filtrate_kg_h: float
    filtrate_density_kg_m3: float
    filtrate_volumetric_m3_h: float
    solids_per_filtrate_volume_kg_m3: float
    specific_resistance_m_per_kg: float
    medium_resistance_per_m: float
    pressure_drop_pa: float
    filtrate_viscosity_pa_s: float
    formation_time_s: float
    cycle_s: float
    form_fraction: float
    wash_fraction: float
    dry_fraction: float
    ruth_a_s_per_m2: float
    ruth_b_s_per_m: float
    filtrate_volume_per_area_m3_m2: float
    filter_area_m2: float
    p2o5_product_kg_h: float
    p2o5_flux_t_m2_day: float
    filtrate_flux_m3_m2_h: float
    cake_formation_solids_flux_kg_m2_h: float
    equivalent_cycle_filtrate_m3: float
    notes: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def solve_ruth_filtration(
    dry_solids_kg_h: float,
    bulk_filtrate_kg_h: float,
    p2o5_product_kg_h: float,
    cfg: FilterConfig,
) -> RuthFilterResult:
    """Size a constant-pressure filter using Ruth's equation.

    (mu*alpha*c_s/(2*dP))*v^2 + (mu*R_m/dP)*v = t_f
    A = (dry solids per cycle)/(c_s*v) = (bulk filtrate volume per cycle)/v
    c_s = dry solids flow / bulk filtrate volumetric flow [kg solids/m3 filtrate]
    """
    if dry_solids_kg_h <= 0 or bulk_filtrate_kg_h <= 0:
        raise ValueError("Ruth sizing requires positive dry solids and bulk filtrate flow.")
    if cfg.filtrate_density_kg_m3 <= 0 or cfg.filtrate_viscosity_pa_s <= 0:
        raise ValueError("Filtrate density and viscosity must be positive.")
    if cfg.pressure_drop_pa <= 0 or cfg.cycle_s <= 0 or not (0 < cfg.form_fraction < 1):
        raise ValueError("Pressure drop, cycle time and formation fraction must be positive.")
    mu = float(cfg.filtrate_viscosity_pa_s)
    alpha = float(cfg.specific_resistance_m_per_kg)
    rm = float(cfg.medium_resistance_per_m)
    dp = float(cfg.pressure_drop_pa)
    t_f = float(cfg.cycle_s) * float(cfg.form_fraction)
    V_filtrate_m3_h = bulk_filtrate_kg_h / cfg.filtrate_density_kg_m3
    c_s = dry_solids_kg_h / V_filtrate_m3_h
    a = mu * alpha * c_s / (2.0 * dp)
    b = mu * rm / dp
    disc = b * b + 4.0 * a * t_f
    v = (-b + math.sqrt(disc)) / (2.0 * a) if a > 0 else t_f / b
    if v <= 0:
        raise ValueError("Ruth equation yielded non-positive filtrate volume per area.")
    area_solids = (dry_solids_kg_h / 3600.0) * float(cfg.cycle_s) / (c_s * v)
    V_per_cycle = V_filtrate_m3_h / 3600.0 * float(cfg.cycle_s)
    area_volume = V_per_cycle / v
    area = 0.5 * (area_solids + area_volume)
    flux = p2o5_product_kg_h / area / 1000.0 * 24.0 if area > 0 else float("nan")
    notes = [
        "Specific cake resistance alpha and medium resistance Rm are user inputs, not predictions from crystal size.",
        "c_s is dry solids per volume of bulk filtrate (the filtrate flow used for product acid).",
        f"Area from solids balance = {area_solids:.2f} m2; area from filtrate volume = {area_volume:.2f} m2; mean reported.",
    ]
    if cfg.wash_viscosity_pa_s is not None:
        notes.append(
            "Wash-sector pressure drop is not solved separately; wash_viscosity_pa_s is recorded but not used in the "
            "single formation-limited Ruth calculation."
        )
    return RuthFilterResult(
        filter_type=cfg.filter_type,
        dry_solids_kg_h=dry_solids_kg_h,
        bulk_filtrate_kg_h=bulk_filtrate_kg_h,
        filtrate_density_kg_m3=cfg.filtrate_density_kg_m3,
        filtrate_volumetric_m3_h=V_filtrate_m3_h,
        solids_per_filtrate_volume_kg_m3=c_s,
        specific_resistance_m_per_kg=alpha,
        medium_resistance_per_m=rm,
        pressure_drop_pa=dp,
        filtrate_viscosity_pa_s=mu,
        formation_time_s=t_f,
        cycle_s=cfg.cycle_s,
        form_fraction=cfg.form_fraction,
        wash_fraction=cfg.wash_fraction,
        dry_fraction=cfg.dry_fraction,
        ruth_a_s_per_m2=a,
        ruth_b_s_per_m=float(b),
        filtrate_volume_per_area_m3_m2=v,
        filter_area_m2=area,
        p2o5_product_kg_h=p2o5_product_kg_h,
        p2o5_flux_t_m2_day=flux,
        filtrate_flux_m3_m2_h=(V_filtrate_m3_h / area) if area > 0 else float("nan"),
        cake_formation_solids_flux_kg_m2_h=(dry_solids_kg_h / area) if area > 0 else float("nan"),
        equivalent_cycle_filtrate_m3=V_per_cycle,
        notes=notes,
    )
