"""Simplified flash-cooling and enthalpy balance.

This is not an electrolyte VLE property package.  Water vapour pressure uses
the Antoine equation; latent heat uses steam-table values at saturation and a
Watson extrapolation outside 0-100 C.  Reaction enthalpies use standard
formation enthalpies at 298.15 K.  All terms and closure errors are reported.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np
from scipy.optimize import brentq

from .inputs import EnergyConfig, OperatingConditions

# Antoine equation for water (NIST), log10(P/mmHg) = A - B/(C + T/C), 1-100 C.
ANTOINE_A, ANTOINE_B, ANTOINE_C = 8.07131, 1730.63, 233.426
# Saturation latent heat of water (kJ/kg): steam-table values at 0, 25, 50, 75, 100 C.
_LATENT_T = np.array([0.0, 25.0, 50.0, 75.0, 100.0])
_LATENT_H = np.array([2500.9, 2441.7, 2382.0, 2321.0, 2256.9])
_WATER_TC_K = 647.096
_WATER_LB = 2256.9
_WATER_TB_K = 373.15


def water_vapor_pressure_bar(temperature_c: float) -> float:
    """Saturation pressure of water in bar (Antoine, valid ~1-100 C)."""
    t = float(temperature_c)
    if t <= -50 or t > 200:
        raise ValueError("Antoine water correlation is used only within -50..200 C.")
    p_mmhg = 10.0 ** (ANTOINE_A - ANTOINE_B / (ANTOINE_C + t))
    return p_mmhg * 1.01325 / 760.0


def saturation_temperature_c(pressure_bar: float) -> float:
    """Boiling temperature of water at a given pressure in bar."""
    if pressure_bar <= 0:
        raise ValueError("Pressure must be > 0 bar.")
    p_mmhg = pressure_bar * 760.0 / 1.01325
    if p_mmhg <= 0.1 or p_mmhg >= 7600:
        raise ValueError("Flash pressure is outside the range covered by the Antoine correlation.")
    return ANTOINE_B / (ANTOINE_A - math.log10(p_mmhg)) - ANTOINE_C


def water_latent_heat_kj_kg(temperature_c: float) -> float:
    """Latent heat of vaporisation of water (kJ/kg)."""
    t = float(temperature_c)
    if 0.0 <= t <= 100.0:
        return float(np.interp(t, _LATENT_T, _LATENT_H))
    tk = t + 273.15
    if tk >= _WATER_TC_K:
        raise ValueError("Temperature exceeds water critical point.")
    tr = tk / _WATER_TC_K
    trb = _WATER_TB_K / _WATER_TC_K
    return float(_WATER_LB * ((1.0 - tr) / (1.0 - trb)) ** 0.38)


@dataclass
class SensibleHeatTerm:
    feed: str
    mass_kg_h: float
    cp_kj_kg_k: float
    inlet_temperature_c: float
    target_temperature_c: float
    duty_kw: float

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class EnergyResult:
    reactor_temperature_c: float
    flash_temperature_c: float
    flash_pressure_bar: float
    flash_pressure_mode: str
    saturation_pressure_at_flash_c_bar: float
    pressure_consistency_pct: float
    latent_heat_kj_kg: float
    reaction_heat_kw: float
    dilution_heat_kw: float
    extra_heat_kw: float
    sensible_terms: List[SensibleHeatTerm]
    sensible_heat_kw: float
    heat_loss_kw: float
    net_heat_available_kw: float
    slurry_cooling_sensible_kw: float
    evaporation_duty_target_kw: float
    evaporation_duty_kw: float
    water_evaporated_kg_h: float
    water_evaporated_kg_s: float
    energy_balance_error_kw: float
    energy_balance_error_pct: float
    energy_balance_status: str
    max_evaporation_limit_kg_h: Optional[float] = None
    warnings: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        d = asdict(self)
        return d


def compute_energy_balance(
    feed_terms: Sequence[Mapping[str, float]],
    q_reaction_kw: float,
    h3po4_solution_mass_kg_h: float,
    h2so4_fed_mass_kg_h: float,
    conditions: OperatingConditions,
    energy: EnergyConfig,
    base_slurry_mass_kg_h: Optional[float] = None,
    max_evaporation_kg_h: Optional[float] = None,
) -> EnergyResult:
    """Solve the integrated reactor + flash-cooler enthalpy balance.

    ``feed_terms`` contains every external feed: mass_kg_h, cp_kj_kg_k,
    inlet_temperature_c and feed name.  Internal recycle is assumed to return
    at the flash temperature and cancels in the overall enthalpy balance.
    """
    warnings: List[str] = []
    tr = float(conditions.reactor_temperature_c)
    if conditions.flash_temperature_mode == "pressure":
        tf = saturation_temperature_c(float(conditions.flash_pressure_bar))
        if tf > tr + 1e-9:
            raise ValueError(
                f"Flash pressure {conditions.flash_pressure_bar} bar gives T_sat={tf:.2f} C, above the reactor "
                f"temperature {tr:.2f} C. Increase reactor temperature or reduce pressure."
            )
    else:
        tf = float(conditions.flash_temperature_c)
    if tf > tr + 1e-9:
        raise ValueError("flash_temperature_c cannot exceed reactor_temperature_c.")

    p_sat = water_vapor_pressure_bar(tf)
    p_spec = float(conditions.flash_pressure_bar)
    p_rel = 100.0 * (p_spec - p_sat) / p_sat if p_sat > 0 else float("nan")
    if conditions.flash_temperature_mode == "temperature" and abs(p_rel) > 5.0:
        warnings.append(
            f"Specified flash pressure {p_spec:.4f} bar differs from water saturation pressure at "
            f"{tf:.2f} C ({p_sat:.4f} bar) by {p_rel:+.1f}%. In temperature mode, T_flash controls the flash model; "
            "consider using flash_temperature_mode='pressure' or correcting P."
        )

    latent = (
        float(energy.latent_heat_override_kj_per_kg)
        if energy.latent_heat_override_kj_per_kg is not None
        else water_latent_heat_kj_kg(tf)
    )
    if energy.latent_heat_override_kj_per_kg is not None:
        warnings.append("User-supplied latent heat override is in use.")

    sensible_terms: List[SensibleHeatTerm] = []
    for ft in feed_terms:
        mass = float(ft.get("mass_kg_h", 0.0))
        cp = float(ft.get("cp_kj_kg_k", 0.0))
        t_in = float(ft.get("inlet_temperature_c", 25.0))
        duty = mass * cp * (tr - t_in) / 3600.0
        sensible_terms.append(SensibleHeatTerm(
            feed=str(ft.get("feed", "feed")), mass_kg_h=mass, cp_kj_kg_k=cp,
            inlet_temperature_c=t_in, target_temperature_c=tr, duty_kw=duty,
        ))
    q_sensible = sum(s.duty_kw for s in sensible_terms)

    q_dil = (h3po4_solution_mass_kg_h * energy.h3po4_solution_heat_kj_per_kg
             + h2so4_fed_mass_kg_h * energy.h2so4_dilution_heat_kj_per_kg) / 3600.0
    q_extra = float(energy.extra_heat_kw)
    q_loss = float(energy.heat_loss_kw)
    q_net = q_reaction_kw + q_dil + q_extra - q_sensible - q_loss

    delta_t = max(0.0, tr - tf)
    q_cool = 0.0
    if delta_t > 0.0 and base_slurry_mass_kg_h is not None:
        q_cool = base_slurry_mass_kg_h * energy.slurry_cp_kj_kg_k * delta_t / 3600.0

    q_target = q_net - q_cool
    warnings_local: List[str] = []
    if q_target > 0.0:
        evap_kg_h = q_target * 3600.0 / latent
        status = "closed"
    else:
        evap_kg_h = 0.0
        status = "heat_deficit_no_evaporation"
        warnings_local.append(
            "Net heat available after sensible heating is negative; no flash evaporation occurs and the "
            "specified flash outlet temperature is not attainable without external heating."
        )
    limited = False
    if max_evaporation_kg_h is not None and evap_kg_h > max(0.0, max_evaporation_kg_h):
        evap_kg_h = max(0.0, max_evaporation_kg_h)
        limited = True
        status = "water_limited"
        warnings_local.append(
            "Available liquid water is insufficient for the enthalpy-balance evaporation; evaporation was capped "
            "and the unremoved heat is reported as an energy-balance residual."
        )
    q_evap = evap_kg_h * latent / 3600.0
    error_kw = q_target - q_evap
    gross_scale = abs(q_reaction_kw) + abs(q_dil) + abs(q_extra) + abs(q_sensible) + abs(q_loss) + 1e-9
    error_pct = 100.0 * error_kw / gross_scale
    if status == "closed":
        status = "closed_within_water_limit" if limited else "closed"
    warnings.extend(warnings_local)

    return EnergyResult(
        reactor_temperature_c=tr,
        flash_temperature_c=tf,
        flash_pressure_bar=p_spec,
        flash_pressure_mode=conditions.flash_temperature_mode,
        saturation_pressure_at_flash_c_bar=p_sat,
        pressure_consistency_pct=p_rel,
        latent_heat_kj_kg=latent,
        reaction_heat_kw=q_reaction_kw,
        dilution_heat_kw=q_dil,
        extra_heat_kw=q_extra,
        sensible_terms=sensible_terms,
        sensible_heat_kw=q_sensible,
        heat_loss_kw=q_loss,
        net_heat_available_kw=q_target,
        slurry_cooling_sensible_kw=q_cool,
        evaporation_duty_target_kw=q_target,
        evaporation_duty_kw=q_evap,
        water_evaporated_kg_h=evap_kg_h,
        water_evaporated_kg_s=evap_kg_h / 3600.0,
        energy_balance_error_kw=error_kw,
        energy_balance_error_pct=error_pct,
        energy_balance_status=status,
        max_evaporation_limit_kg_h=max_evaporation_kg_h,
        warnings=warnings,
    )
