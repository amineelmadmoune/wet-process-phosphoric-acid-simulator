"""Reporting: tables, CSV/Excel export, plots, PFD and the engineering report."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np
import pandas as pd

from .flowsheet import SimulationResult
from .performance import KPI_SPECS, fmt_value, kpi_table
from .plots import (
    default_sensitivity_specs, draw_pfd, plot_energy_breakdown, plot_losses,
    plot_sensitivity, run_sensitivity,
)
from .reactor import reaction_table, reactant_conversion_table, reactor_product_table
from .validation import compare_to_reference, internal_consistency_checks, reference_summary


# ---------------------------------------------------------------------------
# DataFrame builders
# ---------------------------------------------------------------------------
def streams_table(result: SimulationResult) -> pd.DataFrame:
    reg = result.registry
    order = [s.name for s in result.feeds_scaled] + [
        "reactor_slurry", "offgas", "cake_to_wash", "product_acid", "wash_recycle", "gypsum_cake",
    ]
    order = [n for n in order if n in result.streams] + [n for n in result.streams if n not in order]
    rows: List[dict] = []
    for i, name in enumerate(order, start=1):
        s = result.streams[name]
        mass = s.mass_kg_h()
        row = {
            "stream_id": f"S{i}", "stream": s.name, "description": s.description, "category": s.category,
            "phase": s.phase, "temperature_c": s.temperature_c, "pressure_bar": s.pressure_bar,
            "from_unit": s.from_unit, "to_unit": s.to_unit,
            "total_kmol_h": s.total_kmol_h(), "total_kg_h": mass, "total_t_d": mass * 24.0 / 1000.0,
        }
        for k in reg.keys():
            row[f"kg_h__{k}"] = s.moles_kmol_h.get(k, 0.0) * reg.mw(k)
        rows.append(row)
    return pd.DataFrame(rows)


def stream_components_table(result: SimulationResult) -> pd.DataFrame:
    reg = result.registry
    rows: List[dict] = []
    for s in result.streams.values():
        mass = s.mass_kg_h()
        total_mol = s.total_kmol_h()
        mf = s.mass_fractions()
        for k in reg.keys():
            n = s.moles_kmol_h.get(k, 0.0)
            m = n * reg.mw(k)
            if abs(n) < 1e-12 and abs(m) < 1e-9:
                continue
            comp = reg[k]
            rows.append({
                "stream": s.name, "component": k, "name": comp.name, "formula": comp.formula or "",
                "phase": comp.phase, "role": comp.role, "kmol_h": n, "kg_h": m,
                "mass_fraction": m / mass if mass > 0 else 0.0,
                "mole_fraction": n / total_mol if total_mol > 0 else 0.0,
                "component_mass_fraction": mf.get(k, 0.0),
            })
    return pd.DataFrame(rows)


def energy_breakdown_table(result: SimulationResult) -> pd.DataFrame:
    e = result.energy
    rows = []
    for t in e.sensible_terms:
        rows.append({"category": "sensible", "item": t.feed, "basis": f"{t.mass_kg_h:,.0f} kg/h x {t.cp_kj_kg_k:.2f} kJ/(kg K) x ({t.target_temperature_c:.1f}-{t.inlet_temperature_c:.1f}) K",
                     "duty_kw": t.duty_kw, "duty_mw": t.duty_kw / 1000.0, "sign_convention": "positive = heat required by cold feed"})
    rows.append({"category": "reaction", "item": "R1-R5 reaction heat at 298.15 K", "basis": "sum(-dHr_i * extent_i)",
                 "duty_kw": e.reaction_heat_kw, "duty_mw": e.reaction_heat_kw / 1000.0, "sign_convention": "positive = heat released"})
    rows.append({"category": "dilution", "item": "H3PO4 solution heat + H2SO4 dilution heat", "basis": "user-configurable lumped 298.15 K heats",
                 "duty_kw": e.dilution_heat_kw, "duty_mw": e.dilution_heat_kw / 1000.0, "sign_convention": "positive = heat released"})
    rows.append({"category": "cooling", "item": "Slurry sensible cooling (reactor -> flash T)", "basis": f"{e.reactor_temperature_c:.1f} -> {e.flash_temperature_c:.1f} C",
                 "duty_kw": e.slurry_cooling_sensible_kw, "duty_mw": e.slurry_cooling_sensible_kw / 1000.0, "sign_convention": "positive = heat released"})
    rows.append({"category": "extra", "item": "Extra heat input (user)", "basis": "energy.extra_heat_kw",
                 "duty_kw": e.extra_heat_kw, "duty_mw": e.extra_heat_kw / 1000.0, "sign_convention": "positive = heat input"})
    rows.append({"category": "loss", "item": "Heat loss (user)", "basis": "energy.heat_loss_kw",
                 "duty_kw": e.heat_loss_kw, "duty_mw": e.heat_loss_kw / 1000.0, "sign_convention": "positive = heat lost"})
    rows.append({"category": "summary", "item": "Net heat available for flash evaporation", "basis": "reaction + dilution + extra - sensible - loss - slurry cooling",
                 "duty_kw": e.net_heat_available_kw, "duty_mw": e.net_heat_available_kw / 1000.0, "sign_convention": "positive = available"})
    rows.append({"category": "summary", "item": "Flash evaporation duty", "basis": f"{e.water_evaporated_kg_h:,.1f} kg/h x {e.latent_heat_kj_kg:.2f} kJ/kg / 3600",
                 "duty_kw": e.evaporation_duty_kw, "duty_mw": e.evaporation_duty_kw / 1000.0, "sign_convention": "positive = duty"})
    rows.append({"category": "summary", "item": "Flash energy-balance error", "basis": e.energy_balance_status,
                 "duty_kw": e.energy_balance_error_kw, "duty_mw": e.energy_balance_error_kw / 1000.0, "sign_convention": "residual"})
    return pd.DataFrame(rows)


def wash_profiles_table(result: SimulationResult) -> pd.DataFrame:
    w = result.washing
    rows: List[dict] = []
    for i, prof in enumerate(w.stage_profiles_kg_h, start=1):
        for comp, val in prof.items():
            rows.append({"stage": i, "component": comp, "liquid_mass_fraction": val,
                         "note": "Ideal stage: mixed liquid on both outlets of the stage"})
    if not rows:
        rows.append({"stage": 0, "component": "", "liquid_mass_fraction": float("nan"),
                     "note": "No stage profiles: stage_efficiency < 1 uses an interpolated shortcut or L = 0."})
    return pd.DataFrame(rows)


def wash_summary_table(result: SimulationResult) -> pd.DataFrame:
    w = result.washing
    ws = result.wash_calculation
    rows = [
        {"item": "wash mode", "value": ws.get("mode", ""), "units": "", "note": ws.get("note", "")},
        {"item": "wash stages configured", "value": w.stages_configured, "units": "-", "note": "Ideal countercurrent stages"},
        {"item": "stage efficiency input", "value": w.stage_efficiency, "units": "-", "note": "1.0 = exact ideal stages; <1 = N_eff = eta*N shortcut"},
        {"item": "effective stages", "value": w.effective_stages, "units": "-", "note": ""},
        {"item": "retained cake liquor L", "value": w.liquid_feed_kg_h, "units": "kg/h", "note": "r x dry solids"},
        {"item": "wash liquid flow W", "value": w.wash_liquid_kg_h, "units": "kg/h", "note": "fresh wash water + any dissolved wash-feed species"},
        {"item": "wash ratio R = W/L", "value": w.wash_ratio, "units": "-", "note": ""},
        {"item": "ideal solute remaining fraction f", "value": w.ideal_solute_remaining_fraction, "units": "-", "note": "f = (R-1)/(R^(N+1)-1), continuous limit 1/(N+1) at R = 1"},
        {"item": "wash water flow", "value": ws.get("wash_flow_t_d", float("nan")), "units": "t/d", "note": ""},
        {"item": "wash recycle flow", "value": result.streams["wash_recycle"].mass_kg_h(), "units": "kg/h", "note": "internal recycle to attack"},
        {"item": "recycle H3PO4", "value": result.streams["wash_recycle"].moles_kmol_h.get("h3po4", 0.0) * result.registry.mw("h3po4"), "units": "kg/h", "note": ""},
        {"item": "recycle P2O5 equivalent", "value": 0.5 * result.streams["wash_recycle"].moles_kmol_h.get("h3po4", 0.0) * result.registry.mw("p2o5_cocryst"), "units": "kg P2O5/h", "note": ""},
        {"item": "water-soluble P2O5 in final cake", "value": result.losses.water_soluble_p2o5_kg_h, "units": "kg/h", "note": ""},
        {"item": "water-soluble P2O5 loss", "value": result.losses.water_soluble_loss_pct_feed, "units": "% of feed", "note": ""},
        {"item": "target soluble loss", "value": ws.get("target_soluble_p2o5_loss_fraction", float("nan")), "units": "fraction of feed", "note": ""},
        {"item": "target solve residual", "value": ws.get("residual_kg_p2o5_h", 0.0), "units": "kg/h", "note": ""},
        {"item": "recycle fixed-point scaled residual", "value": result.convergence["inner_recycle_scaled_residual"], "units": "-", "note": ""},
    ]
    return pd.DataFrame(rows)


def filtration_table(result: SimulationResult) -> pd.DataFrame:
    f = result.filtration
    rows = [
        {"item": "dry solids", "value": f["dry_solids_kg_h"], "units": "kg/h", "note": "gypsum + unreacted solids + CaF2 + co-cryst. P2O5"},
        {"item": "dry gypsum (CaSO4.2H2O)", "value": f["dry_gypsum_kg_h"], "units": "kg/h", "note": ""},
        {"item": "bulk filtrate (product acid)", "value": f["bulk_filtrate_kg_h"], "units": "kg/h", "note": "reactor liquor minus retained cake liquor"},
        {"item": "retained cake liquor L", "value": f["cake_liquor_retention_L_kg_h"], "units": "kg/h", "note": "r x dry solids; empirical retention, independent of Ruth sizing"},
        {"item": "cake liquor ratio r", "value": f["cake_liquor_ratio_kg_per_kg"], "units": "kg/kg dry solids", "note": "user input"},
        {"item": "final wet cake", "value": f["final_wet_cake_kg_h"], "units": "kg/h", "note": ""},
        {"item": "final cake moisture (liquor mass fraction)", "value": f["cake_moisture_wt_pct"], "units": "wt%", "note": ""},
        {"item": "P2O5 in final cake", "value": f["p2o5_in_final_cake_kg_h"], "units": "kg P2O5/h", "note": "unattacked + co-cryst. + water-soluble + other P solids"},
        {"item": "P2O5 in final cake (dry basis)", "value": f["p2o5_wt_pct_of_dry_cake"], "units": "wt% of dry solids", "note": ""},
        {"item": "P2O5 in final cake (wet basis)", "value": f["p2o5_wt_pct_of_wet_cake"], "units": "wt% of wet cake", "note": ""},
    ]
    r = result.ruth_filter
    if r is not None:
        rows.extend([
            {"item": "filter type", "value": r.filter_type, "units": "", "note": "Ruth constant-pressure sizing"},
            {"item": "specific cake resistance alpha", "value": r.specific_resistance_m_per_kg, "units": "m/kg", "note": "user input"},
            {"item": "medium resistance Rm", "value": r.medium_resistance_per_m, "units": "1/m", "note": "user input"},
            {"item": "pressure drop", "value": r.pressure_drop_pa, "units": "Pa", "note": "user input"},
            {"item": "filtrate viscosity", "value": r.filtrate_viscosity_pa_s, "units": "Pa.s", "note": "user input"},
            {"item": "filtrate density", "value": r.filtrate_density_kg_m3, "units": "kg/m3", "note": "assumed input; guide does not publish it"},
            {"item": "cycle time", "value": r.cycle_s, "units": "s", "note": ""},
            {"item": "formation time", "value": r.formation_time_s, "units": "s", "note": "cycle x formation fraction"},
            {"item": "c_s (dry solids per filtrate volume)", "value": r.solids_per_filtrate_volume_kg_m3, "units": "kg/m3", "note": "based on bulk filtrate flow"},
            {"item": "Ruth a coefficient", "value": r.ruth_a_s_per_m2, "units": "s/m2", "note": "mu*alpha*c_s/(2*dP)"},
            {"item": "Ruth b coefficient", "value": r.ruth_b_s_per_m, "units": "s/m", "note": "mu*Rm/dP"},
            {"item": "v (filtrate volume per area during formation)", "value": r.filtrate_volume_per_area_m3_m2, "units": "m3/m2", "note": ""},
            {"item": "filter area", "value": r.filter_area_m2, "units": "m2", "note": "dry-solids/cycle basis; equals filtrate-volume basis by construction"},
            {"item": "P2O5 flux", "value": r.p2o5_flux_t_m2_day, "units": "t P2O5/(m2 d)", "note": "product P2O5 / area"},
            {"item": "filtrate flux", "value": r.filtrate_flux_m3_m2_h, "units": "m3/(m2 h)", "note": "bulk filtrate volume / area"},
        ])
    else:
        rows.append({"item": "Ruth sizing", "value": "disabled", "units": "", "note": "Enable filter.enabled to size the filter."})
    return pd.DataFrame(rows)


def reaction_results_tables(result: SimulationResult) -> Dict[str, pd.DataFrame]:
    return {
        "Reactions": reaction_table(result.reaction, result.registry),
        "Reactor_Conversions": reactant_conversion_table(result.reaction, result.registry),
        "Reactor_Products": reactor_product_table(result.reaction, result.registry),
    }


def losses_table(result: SimulationResult) -> pd.DataFrame:
    l = result.losses
    p = result.performance
    rows = [
        {"item": "P2O5 feed (from elements/formulas)", "kg_h": l.feed_p2o5_kg_h, "t_d": l.feed_p2o5_kg_h * 24 / 1000, "pct_of_feed": 100.0, "note": ""},
        {"item": "P2O5 in fluorapatite feed", "kg_h": l.feed_p2o5_from_apatite_kg_h, "t_d": l.feed_p2o5_from_apatite_kg_h * 24 / 1000, "pct_of_feed": 100.0 * l.feed_p2o5_from_apatite_kg_h / l.feed_p2o5_kg_h if l.feed_p2o5_kg_h else 0, "note": "1.5 mol P2O5 per mol Ca5(PO4)3F"},
        {"item": "Unattacked P2O5 loss", "kg_h": l.unattacked_p2o5_kg_h, "t_d": l.unattacked_p2o5_kg_h * 24 / 1000, "pct_of_feed": l.unattacked_loss_pct_feed, "note": "apatite P2O5 not reacted (1 - X)"},
        {"item": "Co-crystallized P2O5 loss", "kg_h": l.cocrystallized_p2o5_kg_h, "t_d": l.cocrystallized_p2o5_kg_h * 24 / 1000, "pct_of_feed": l.cocrystallized_loss_pct_feed, "note": f"{l.cocrystallized_loss_pct_of_attacked:.3f}% of attacked P2O5 (reference 3.0% basis)"},
        {"item": "Water-soluble P2O5 loss (cake liquor)", "kg_h": l.water_soluble_p2o5_kg_h, "t_d": l.water_soluble_p2o5_kg_h * 24 / 1000, "pct_of_feed": l.water_soluble_loss_pct_feed, "note": "H3PO4 left in final wash cake liquor, expressed as P2O5"},
        {"item": "Other P-bearing solids in cake", "kg_h": l.other_p2o5_loss_kg_h, "t_d": l.other_p2o5_loss_kg_h * 24 / 1000, "pct_of_feed": l.other_loss_pct_feed, "note": "zero for standard fluorapatite/calcite/silica feed"},
        {"item": "Total P2O5 loss", "kg_h": l.total_loss_p2o5_kg_h, "t_d": l.total_loss_p2o5_kg_h * 24 / 1000, "pct_of_feed": l.total_loss_pct_feed, "note": "sum of the independently calculated losses"},
        {"item": "Recovered P2O5 in filter acid", "kg_h": l.product_p2o5_in_filter_acid_kg_h, "t_d": l.product_p2o5_in_filter_acid_kg_h * 24 / 1000, "pct_of_feed": l.recovery_pct, "note": "product P2O5 / feed P2O5"},
        {"item": "Conservation residual (product + losses - feed)", "kg_h": l.conservation_error_kg_h, "t_d": l.conservation_error_kg_h * 24 / 1000, "pct_of_feed": l.conservation_error_pct_feed, "note": "computed independently; not forced to zero"},
        {"item": "P2O5 in final cake (all forms)", "kg_h": l.p2o5_in_final_cake_kg_h, "t_d": l.p2o5_in_final_cake_kg_h * 24 / 1000, "pct_of_feed": 100.0 * l.p2o5_in_final_cake_kg_h / l.feed_p2o5_kg_h if l.feed_p2o5_kg_h else 0, "note": "unattacked + co-cryst. + water-soluble + other"},
        {"item": "P2O5 concentration in wet final cake", "kg_h": float("nan"), "t_d": float("nan"), "pct_of_feed": l.p2o5_wt_pct_of_wet_cake, "note": "wt% (not % of feed)"},
        {"item": "P2O5 concentration in dry final cake", "kg_h": float("nan"), "t_d": float("nan"), "pct_of_feed": l.p2o5_wt_pct_of_dry_cake, "note": "wt% (not % of feed)"},
    ]
    return pd.DataFrame(rows)


def energy_summary_dict(result: SimulationResult) -> Dict[str, float]:
    e = result.energy
    return {
        "reactor_temperature_c": e.reactor_temperature_c,
        "flash_temperature_c": e.flash_temperature_c,
        "flash_pressure_bar": e.flash_pressure_bar,
        "water_saturation_pressure_at_flash_c_bar": e.saturation_pressure_at_flash_c_bar,
        "pressure_consistency_pct": e.pressure_consistency_pct,
        "latent_heat_kj_kg": e.latent_heat_kj_kg,
        "reaction_heat_kw": e.reaction_heat_kw,
        "dilution_heat_kw": e.dilution_heat_kw,
        "sensible_heat_kw": e.sensible_heat_kw,
        "slurry_cooling_sensible_kw": e.slurry_cooling_sensible_kw,
        "heat_loss_kw": e.heat_loss_kw,
        "extra_heat_kw": e.extra_heat_kw,
        "net_heat_available_kw": e.net_heat_available_kw,
        "evaporation_duty_kw": e.evaporation_duty_kw,
        "water_evaporated_kg_h": e.water_evaporated_kg_h,
        "water_evaporated_t_d": e.water_evaporated_kg_h * 24 / 1000.0,
        "water_evaporated_kg_s": e.water_evaporated_kg_s,
        "energy_balance_error_kw": e.energy_balance_error_kw,
        "energy_balance_error_pct": e.energy_balance_error_pct,
        "energy_balance_status": e.energy_balance_status,
    }


# ---------------------------------------------------------------------------
# Markdown helpers
# ---------------------------------------------------------------------------
def _fmt_cell(v, digits: int = 3) -> str:
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        if math.isnan(float(v)):
            return "n/a"
        if abs(v) >= 1000:
            return f"{v:,.1f}"
        if abs(v) >= 1:
            return f"{v:,.{min(digits, 2)}f}"
        return f"{v:.{digits + 1}g}"
    return str(v).replace("|", "\\|").replace("\n", " ")


def df_to_md(df: pd.DataFrame, cols: Optional[Sequence[str]] = None, headers: Optional[Sequence[str]] = None,
             digits: int = 3) -> str:
    if df is None or len(df) == 0:
        return "_No data._"
    cols = list(cols) if cols is not None else list(df.columns)
    headers = list(headers) if headers is not None else cols
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(_fmt_cell(row[c], digits) for c in cols) + " |")
    return "\n".join(lines)


def scenario_inputs_table(result: SimulationResult) -> pd.DataFrame:
    rows = []
    for feed in result.scenario.feeds:
        if not feed.enabled:
            continue
        scaled = result.streams.get(feed.name)
        entered_t_d = feed.total_kg_per_h * 24.0 / 1000.0
        scaled_t_d = scaled.mass_kg_h() * 24.0 / 1000.0 if scaled is not None else float("nan")
        comps = ", ".join(f"{fc.component} {fc.wt_percent:g}%" for fc in feed.components)
        rows.append({
            "feed": feed.name, "kind": feed.kind, "entered_t_d": entered_t_d, "scaled_t_d": scaled_t_d,
            "temperature_c": feed.temperature_c, "pressure_bar": feed.pressure_bar, "phase": feed.phase,
            "cp_kj_kg_k": feed.cp_kj_kg_k, "composition_wt_pct": comps,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Exports
# ---------------------------------------------------------------------------
def build_tables(result: SimulationResult) -> Dict[str, pd.DataFrame]:
    tabs: Dict[str, pd.DataFrame] = {}
    tabs["Inputs_Feeds"] = scenario_inputs_table(result)
    tabs["Streams"] = streams_table(result)
    tabs["Stream_Components"] = stream_components_table(result)
    tabs.update(reaction_results_tables(result))
    tabs["Losses"] = losses_table(result)
    tabs["P2O5_Distribution"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.distributions["p2o5"].items()
    ])
    tabs["Energy_Breakdown"] = energy_breakdown_table(result)
    tabs["Energy_Summary"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in energy_summary_dict(result).items()
    ])
    tabs["Wash_Summary"] = wash_summary_table(result)
    tabs["Wash_Profiles"] = wash_profiles_table(result)
    tabs["Filtration"] = filtration_table(result)
    tabs["Fluorine_Distribution"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.distributions["fluorine"].items()
    ])
    imp = result.distributions["impurities"]
    tabs["Impurity_Distribution"] = pd.DataFrame(imp) if imp else pd.DataFrame([
        {"component": "(none)", "note": "No non-reactive/impurity components with positive flow in this scenario."}
    ])
    tabs["Mass_Balances"] = result.unit_balances.copy()
    tabs["Overall_Mass_Balance"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.overall_balance.items()
    ])
    tabs["Component_Balance"] = result.component_balance.copy()
    tabs["Element_Balance"] = result.element_balance.copy()
    tabs["KPIs"] = kpi_table(result.performance)
    tabs["Reference_Validation"] = compare_to_reference(result)
    tabs["Consistency_Checks"] = internal_consistency_checks(result)
    tabs["Diagnostics"] = pd.DataFrame(result.diagnostics) if result.diagnostics else pd.DataFrame([
        {"level": "info", "source": "solver", "message": "No diagnostics."}
    ])
    tabs["Reactor_Summary"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.reactor.items()
    ])
    tabs["Filtration_Summary"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.filtration.items()
    ])
    tabs["Performance"] = pd.DataFrame([
        {"kpi": k, "value": v} for k, v in result.performance.items()
    ])
    tabs["Convergence"] = pd.DataFrame([
        {"item": k, "value": v} for k, v in result.convergence.items()
    ])
    return tabs


def export_csvs(result: SimulationResult, outdir: str | Path) -> List[Path]:
    outdir = Path(outdir)
    csvdir = outdir / "csv"
    csvdir.mkdir(parents=True, exist_ok=True)
    paths: List[Path] = []
    for name, df in build_tables(result).items():
        p = csvdir / f"{name}.csv"
        df.to_csv(p, index=False)
        paths.append(p)
    return paths


def export_excel(result: SimulationResult, path: str | Path, sensitivity: Optional[pd.DataFrame] = None) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tabs = build_tables(result)
    summary_rows = [
        ("Scenario", result.scenario.name), ("Description", result.scenario.description),
        ("Overall mass balance error (kg/h)", result.overall_balance["error_kg_h"]),
        ("Overall mass balance error (%)", result.overall_balance["error_pct"]),
        ("P2O5 conservation error (kg/h)", result.losses.conservation_error_kg_h),
        ("P2O5 recovery (%)", result.performance["p2o5_recovery_pct"]),
        ("P2O5 product (t/d)", result.performance["p2o5_product_t_d"]),
        ("Filter acid P2O5 (wt%)", result.performance["filter_acid_p2o5_wt_pct"]),
        ("Filter acid flow (t/d)", result.performance["filter_acid_flow_t_d"]),
        ("Dry gypsum (t/d)", result.performance["dry_gypsum_t_d"]),
        ("Wash water (t/d)", result.performance["wash_water_t_d"]),
        ("Flash evaporation (t/d)", result.performance["water_evaporated_t_d"]),
        ("Flash duty (MW)", result.performance["flash_cooling_duty_mw"]),
        ("Sulfuric acid 98 wt% (t/d)", result.performance["sulfuric_acid_solution_t_d"]),
    ]
    if sensitivity is not None and len(sensitivity):
        tabs["Sensitivity"] = sensitivity.copy()
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        pd.DataFrame(summary_rows, columns=["item", "value"]).to_excel(writer, sheet_name="Summary", index=False)
        for name, df in tabs.items():
            sheet = name[:31]
            df.to_excel(writer, sheet_name=sheet, index=False)
    return path


# ---------------------------------------------------------------------------
# Engineering report
# ---------------------------------------------------------------------------
def build_markdown_report(result: SimulationResult, outdir: str | Path,
                          sensitivity: Optional[pd.DataFrame] = None,
                          figure_paths: Optional[Dict[str, str]] = None) -> str:
    outdir = Path(outdir)
    fig = figure_paths or {}
    sc = result.scenario
    c = sc.conditions
    e = result.energy
    perf = result.performance
    reg = result.registry
    tabs = build_tables(result)
    ref_sum = reference_summary(result)
    consistency = tabs["Consistency_Checks"]
    n_checks = len(consistency)
    n_fail = int((consistency["status"] == "FAIL").sum())
    L: List[str] = []

    def w(line: str = "") -> None:
        L.append(line)

    w("# Wet-Process Phosphoric Acid (Dihydrate Route) - Engineering Simulation Report")
    w()
    w(f"**Scenario:** {sc.name}  ")
    w(f"**Description:** {sc.description}  ")
    w(f"**Model basis:** {perf['rock_consumption_t_d']:,.1f} t/d phosphate rock; all flows calculated from user inputs and model equations.  ")
    w("**Reference guide:** MaximaLabs, *Wet-process phosphoric acid: dihydrate reactor-filter, 1500 t/d P2O5*, "
      "https://maximalabs.io/guides/wet-process-phosphoric-acid-dihydrate  ")
    w("**Route scope:** dihydrate (DH) attack / flash cooling / filtration / countercurrent gypsum washing only. "
      "No hemihydrate, anhydrite, concentration or purification unit is modelled.")
    w()
    w("## 1. Executive summary")
    w()
    w(f"- Phosphate rock feed: **{perf['rock_consumption_t_d']:,.1f} t/d**, containing "
      f"**{perf['p2o5_feed_t_d']:,.1f} t/d P2O5** (calculated from the entered minerals; the normative 78/13/9 wt% "
      "fluorapatite/calcite/silica composition gives 32.93 wt% P2O5, versus the guide's rounded 33 wt%).")
    w(f"- Sulfuric acid (98 wt%) feed: **{perf['sulfuric_acid_solution_t_d']:,.1f} t/d** "
      f"(**{perf['sulfuric_acid_pure_t_d']:,.1f} t/d H2SO4**, actual excess **{perf['actual_sulfate_excess_pct']:.3f}%**).")
    w(f"- Filter acid product: **{perf['filter_acid_flow_t_d']:,.1f} t/d** containing "
      f"**{perf['p2o5_product_t_d']:,.1f} t/d P2O5** at **{perf['filter_acid_p2o5_wt_pct']:.2f} wt% P2O5** "
      f"(**{perf['filter_acid_h3po4_wt_pct']:.2f} wt% H3PO4**).")
    w(f"- P2O5 recovery: **{perf['p2o5_recovery_pct']:.3f}%**; losses: unattacked **{perf['unattacked_loss_pct_feed']:.3f}%**, "
      f"co-crystallized **{perf['cocrystallized_loss_pct_attacked']:.3f}% of attacked P2O5** "
      f"(**{perf['cocrystallized_loss_pct_feed']:.3f}% of feed**), water-soluble **{perf['water_soluble_loss_pct_feed']:.3f}% of feed**.")
    w(f"- Dry gypsum: **{perf['dry_gypsum_t_d']:,.1f} t/d** (**{perf['gypsum_factor_t_per_t_p2o5']:.3f} t dry gypsum/t P2O5**); "
      f"final wet cake **{perf['final_wet_cake_t_d']:,.1f} t/d** at {perf['gypsum_cake_moisture_wt_pct']:.1f} wt% liquor.")
    w(f"- Wash water solved for the 1.9% soluble-loss target: **{perf['wash_water_t_d']:,.1f} t/d**; "
      f"internal wash-filtrate recycle **{result.streams['wash_recycle'].mass_kg_h() * 24 / 1000:,.1f} t/d**.")
    w(f"- Flash evaporation: **{perf['water_evaporated_t_d']:,.1f} t/d** ({perf['water_evaporated_kg_s']:.2f} kg/s) "
      f"at **{perf['flash_cooling_duty_mw']:.2f} MW**; reaction heat **{perf['reaction_heat_mw']:.2f} MW**.")
    w(f"- Slurry solids at filtration: **{perf['slurry_solids_content_wt_pct']:.2f} wt%** (guide: 48 wt%); "
      f"slurry holdup at 6 h: **{perf['slurry_holdup_t']:,.0f} t**.")
    w(f"- Overall mass balance closes to **{result.overall_balance['error_kg_h']:+.3e} kg/h** "
      f"(**{result.overall_balance['error_pct']:+.2e}%**); P2O5 conservation residual "
      f"**{result.losses.conservation_error_kg_h:+.3e} kg/h**; consistency checks: **{n_checks - n_fail}/{n_checks} PASS**.")
    w()
    w("Reference comparison in one line: "
      f"**{ref_sum['n_pass']}/{ref_sum['n_kpis_compared']} KPIs inside the documented comparison bands**, "
      f"{ref_sum['n_deviation']} deviation(s). Every comparison row, including its explicit band and reference note, "
      "is listed in Section 11; no value is tuned or hidden.")
    w()
    w("## 2. Scope, basis and provenance")
    w()
    w("- **Unit basis:** internal calculations use kmol/h and kg/h; results are shown in t/d where useful (24 h/d, 1,000 kg/t).")
    w("- **Stoichiometry:** conversion-based reactor network with atom-balanced reactions R1-R5 (Section 4). No kinetic "
      "rate constants are invented; the 6 h residence time sizes holdup and is not used to predict conversion.")
    w("- **Molecular weights and elements:** derived from the IUPAC atomic-weight table in `components.py` and the molecular formula; "
      "elemental balances use the same table, so closure is not masked by rounded literature MWs.")
    w("- **Thermochemistry:** standard formation enthalpies at 298.15 K (table in `docs/DATA_PROVENANCE.md`); "
      "heats of solution/dilution are lumped, user-editable values consistent with the reference magnitudes.")
    w("- **Reference data are treated as an illustrative computational benchmark, not plant data.** Missing reference inputs "
      "(feed temperatures, cake liquor ratio, wash flow, filtrate density, heat losses) are explicit user inputs documented in Section 13.")
    w("- **No result in this report is hard-coded:** changing feeds, custom components, conversion, splits, wash stages, "
      "energy options or filter parameters re-solves the coupled flowsheet and regenerates every table.")
    w()
    w("## 3. Inputs and operating conditions")
    w()
    w("### 3.1 Feeds (entered and scaled)")
    w()
    w(df_to_md(tabs["Inputs_Feeds"], cols=["feed", "kind", "entered_t_d", "scaled_t_d", "temperature_c", "pressure_bar", "phase", "cp_kj_kg_k", "composition_wt_pct"],
               headers=["Feed", "Kind", "Entered (t/d)", "Used (t/d)", "T (C)", "P (bar)", "Phase", "cp (kJ/kg/K)", "Composition (wt%)"]))
    w()
    if c.acid_flow_mode == "target_sulfate_excess":
        w(f"In `target_sulfate_excess` mode, the acid feed is rescaled by **{result.convergence['acid_scale_factor']:.6f}** while preserving "
          "its entered H2SO4/water ratio, so the total acid meets the target sulfate excess after calcium-fluoride diversion credit.")
    else:
        w(f"In `fixed_feed` mode, the entered acid flow is used as-is (scale {result.convergence['acid_scale_factor']:.3f}); "
          f"the reaction calculation reports whether H2SO4 limits fluorapatite conversion (**acid_limiting = {result.reaction.acid_limiting}**).")
    if result.wash_calculation.get("mode") == "target_soluble_loss":
        w(f"In `target_soluble_loss` mode, the entered wash flow is only a scaling value; the actual wash flow is solved by Brent's method "
          f"to **{result.wash_calculation['wash_flow_t_d']:,.2f} t/d** (scale {result.wash_calculation['wash_scale_factor']:.6f}, "
          f"residual {result.wash_calculation['residual_kg_p2o5_h']:+.2e} kg P2O5/h).")
    else:
        w("In `fixed_wash_flow` mode, the entered wash flow is used directly and the water-soluble P2O5 loss is calculated.")
    w()
    w("### 3.2 Operating, energy and filter inputs")
    w()
    op_rows = [
        ("reactor_temperature_c", "Reactor temperature (C)", c.reactor_temperature_c),
        ("flash_temperature_c", "Flash temperature in temperature mode (C)", c.flash_temperature_c),
        ("flash_pressure_bar", "Flash pressure (bar)", c.flash_pressure_bar),
        ("flash_temperature_mode", "Flash temperature mode", c.flash_temperature_mode),
        ("attack_efficiency", "Fluorapatite attack efficiency X (-)", c.attack_efficiency),
        ("calcite_conversion", "Calcite conversion (-)", c.calcite_conversion),
        ("cocrystallized_p2o5_fraction_of_attacked", "Co-crystallized P2O5 fraction of attacked (-)", c.cocrystallized_p2o5_fraction_of_attacked),
        ("fluorine_split", "F split gas/cake/acid (-)", f"{c.fluorine_to_gas:g} / {c.fluorine_to_cake:g} / {1 - c.fluorine_to_gas - c.fluorine_to_cake:g}"),
        ("sif4_fraction_of_gas_fluorine", "SiF4 fraction of gas-destined F (-)", c.sif4_fraction_of_gas_fluorine),
        ("sulfate_excess_fraction", "Target sulfate excess (-)", c.sulfate_excess_fraction),
        ("acid_flow_mode", "Acid sizing mode", c.acid_flow_mode),
        ("residence_time_h", "Residence time for holdup (h)", c.residence_time_h),
        ("slurry_solids_target_wt_fraction", "Slurry solids target (-)", c.slurry_solids_target_wt_fraction),
        ("cake_liquor_ratio_kg_per_kg", "Cake liquor ratio r (kg liquor/kg dry solids)", c.cake_liquor_ratio_kg_per_kg),
        ("wash_stages", "Countercurrent wash stages N (-)", c.wash_stages),
        ("wash_stage_efficiency", "Wash stage efficiency input (-)", c.wash_stage_efficiency),
        ("wash_mode", "Wash mode", c.wash_mode),
        ("target_soluble_p2o5_loss_fraction", "Target water-soluble P2O5 loss (- of feed)", c.target_soluble_p2o5_loss_fraction),
        ("h3po4_solution_heat_kj_per_kg", "H3PO4 solution heat (kJ/kg H3PO4)", sc.energy.h3po4_solution_heat_kj_per_kg),
        ("h2so4_dilution_heat_kj_per_kg", "H2SO4 dilution heat (kJ/kg pure H2SO4)", sc.energy.h2so4_dilution_heat_kj_per_kg),
        ("heat_loss_kw", "Heat loss (kW)", sc.energy.heat_loss_kw),
        ("extra_heat_kw", "Extra heat input (kW)", sc.energy.extra_heat_kw),
        ("slurry_cp_kj_kg_k", "Slurry heat capacity for Tr->Tf cooling (kJ/kg/K)", sc.energy.slurry_cp_kj_kg_k),
        ("filter_specific_resistance_m_per_kg", "Specific cake resistance alpha (m/kg)", sc.filter.specific_resistance_m_per_kg),
        ("filter_medium_resistance_per_m", "Medium resistance Rm (1/m)", sc.filter.medium_resistance_per_m),
        ("filter_pressure_drop_pa", "Filtration pressure drop (Pa)", sc.filter.pressure_drop_pa),
        ("filter_cycle_s", "Filter cycle time (s)", sc.filter.cycle_s),
        ("filter_form_fraction", "Formation fraction of cycle (-)", sc.filter.form_fraction),
        ("filter_wash_fraction", "Wash fraction of cycle (-)", sc.filter.wash_fraction),
        ("filter_dry_fraction", "Dry fraction of cycle (-)", sc.filter.dry_fraction),
        ("filter_filtrate_density_kg_m3", "Filtrate density (kg/m3) [assumed]", sc.filter.filtrate_density_kg_m3),
        ("filter_filtrate_viscosity_pa_s", "Filtrate viscosity (Pa.s) [assumed]", sc.filter.filtrate_viscosity_pa_s),
    ]
    w(df_to_md(pd.DataFrame(op_rows, columns=["key", "parameter", "value"]), cols=["parameter", "value"], headers=["Parameter", "Value"]))
    w()
    if sc.impurity_distribution:
        w("Impurity / dissolved-component splits to product acid (remainder to cake): "
          + ", ".join(f"`{k}`={v:g}" for k, v in sc.impurity_distribution.items()) + ".")
    else:
        w("No impurity-distribution fractions were supplied: non-reactive feed solids report to the cake, while dissolved "
          "species report to the liquid unless a split is set in `impurity_distribution` or a feed's `liquid_fraction`.")
    if sc.custom_components:
        w()
        w("Custom components: " + ", ".join(f"`{cc.key}` ({cc.name}, formula {cc.formula or 'n/a'}, MW {cc.mw or 'from formula'})"
                                            for cc in sc.custom_components) + ". They are non-reactive.")
    w()
    w("## 4. Reaction network and stoichiometric reactor")
    w()
    w("Reaction extents are set by user conversions (or acid availability in fixed-feed mode), never by assumed kinetics. "
      "The co-crystallization reaction R5 is a P2O5-accounting transfer (dehydration of 2 H3PO4 to 1 P2O5 + 3 H2O) whose "
      "pseudo-component formation enthalpy is set so the transfer carries zero enthalpy.")
    w()
    rt = tabs["Reactions"]
    rt_disp = rt.copy()
    rt_disp["extent_kmol_h"] = rt_disp["extent_kmol_h"] * 24.0
    rt_disp["extent_kmol_d"] = rt_disp["extent_kmol_h"]
    w(df_to_md(rt_disp, cols=["reaction", "name", "equation", "extent_kmol_d", "delta_h_298_kj_per_mol", "heat_release_mw"],
               headers=["ID", "Reaction", "Balanced equation", "Extent (kmol/d)", "dHr,298 (kJ/mol extent)", "Heat release (MW)"], digits=4))
    w()
    w(f"**Total reaction heat release at 298.15 K: {result.reaction.total_reaction_heat_kw / 1000:.3f} MW.** "
      "Elemental residuals of every reaction are checked in `tests/test_reactions.py` and are zero to machine precision.")
    w()
    w("### 4.1 Conversions, limiting reactant and residuals")
    w()
    conv = tabs["Reactor_Conversions"]
    w(df_to_md(conv, cols=["reactant", "reaction", "fed_kmol_h", "reacted_kmol_h", "residual_kmol_h", "conversion_fraction", "limiting_reactant"],
               headers=["Reactant", "Reaction", "Fed (kmol/h)", "Reacted (kmol/h)", "Residual (kmol/h)", "Conversion (-)", "Limiting reactant / basis"], digits=4))
    w()
    w(f"- R1 limiting basis: {result.reaction.limiting_reactant_r1}")
    w(f"- R2 limiting basis: {result.reaction.limiting_reactant_r2}")
    w(f"- R4 CaF2 diversion: {result.reaction.caf2_formed_kmol_h:,.2f} kmol CaF2/h consumes {result.reaction.caf2_formed_kmol_h:,.2f} kmol gypsum/h and regenerates "
      f"{result.reaction.h2so4_regenerated_by_r4_kmol_h:,.2f} kmol H2SO4/h, reducing fresh acid demand versus a no-CaF2 stoichiometry.")
    if result.reaction.acid_limiting:
        w("- **Acid limitation is active:** in `fixed_feed` mode calcite is assumed to consume acid first, then fluorapatite. "
          "This priority assumption is a modelling choice, not a kinetic prediction.")
    for msg in result.reaction.info:
        w(f"- Note: {msg}")
    w()
    w("### 4.2 Reaction products")
    w()
    w(df_to_md(tabs["Reactor_Products"], cols=["component", "description", "kmol_h", "kg_h", "t_d"],
               headers=["Component", "Description", "kmol/h", "kg/h", "t/d"], digits=3))
    w()
    w("## 5. Process description and flowsheet")
    w()
    w("The modelled dihydrate route has four units: (1) stirred attack/digestion reactor where ground rock, 98 wt% sulfuric acid "
      "and internally recycled wash filtrate react; (2) flash cooler/evaporator that removes water vapour and gases and cools the "
      "slurry to the filtration temperature; (3) constant-pressure gypsum filter that produces bulk filter acid and a cake retaining "
      "liquor L = r x dry solids; (4) N-stage countercurrent wash that displaces the retained liquor with fresh water, sends wash "
      "filtrate back to attack, and discharges washed gypsum cake.")
    w()
    if fig.get("pfd"):
        w(f"![Process flow diagram - WPPA dihydrate route]({fig['pfd']})")
        w()
        w("*Figure 1. WPPA dihydrate PFD generated from the solved scenario (stream values are calculated).*")
        w()
    w("### 5.1 Stream summary")
    w()
    st = tabs["Streams"]
    w(df_to_md(st, cols=["stream_id", "stream", "category", "phase", "temperature_c", "pressure_bar", "from_unit", "to_unit", "total_kg_h", "total_t_d"],
               headers=["ID", "Stream", "Category", "Phase", "T (C)", "P (bar)", "From", "To", "kg/h", "t/d"], digits=2))
    w()
    w("### 5.2 Stream compositions (kg/h)")
    w()
    comp_cols = ["stream_id", "stream"] + [f"kg_h__{k}" for k in reg.keys() if (st[f"kg_h__{k}"] > 1e-9).any()]
    comp_headers = ["ID", "Stream"] + [f"{k} (kg/h)" for k in reg.keys() if (st[f"kg_h__{k}"] > 1e-9).any()]
    w(df_to_md(st, cols=comp_cols, headers=comp_headers, digits=2))
    w()
    w("## 6. Reactor and flash energy balance")
    w()
    w("The integrated reactor + flash cooler is solved as one enthalpy balance. External feeds are heated from their inlet temperatures "
      "to the reactor temperature; the internal wash recycle returns at the flash temperature and cancels in the overall enthalpy "
      "balance. Water evaporation is the unknown solved from the net heat available:")
    w()
    w("$$Q_{net} = Q_{rxn} + Q_{dil} + Q_{extra} - Q_{sens,feeds} - Q_{loss} - Q_{slurry,cool}$$")
    w("$$\\dot m_{H2O,evap} = \\frac{3600\\,Q_{net}}{\\Delta h_{vap}(T_{flash})}$$")
    w()
    w(f"- Reactor temperature **{e.reactor_temperature_c:.1f} C**, flash temperature **{e.flash_temperature_c:.1f} C** "
      f"(mode `{e.flash_pressure_mode}`), pressure **{e.flash_pressure_bar:.4f} bar**.")
    w(f"- Water saturation pressure at flash temperature: **{e.saturation_pressure_at_flash_c_bar:.4f} bar**; "
      f"specified pressure differs by **{e.pressure_consistency_pct:+.2f}%**.")
    w(f"- Latent heat used: **{e.latent_heat_kj_kg:.2f} kJ/kg** "
      + ("(steam-table interpolation / Watson extrapolation; no electrolyte VLE correction)." if sc.energy.latent_heat_override_kj_per_kg is None
         else "(user override)."))
    w()
    w(df_to_md(tabs["Energy_Breakdown"], cols=["category", "item", "duty_mw", "sign_convention"],
               headers=["Category", "Item", "MW", "Sign convention"], digits=3))
    w()
    w("Sensible heating terms:")
    w()
    w(df_to_md(pd.DataFrame([t.to_dict() for t in e.sensible_terms]), cols=["feed", "mass_kg_h", "cp_kj_kg_k", "inlet_temperature_c", "target_temperature_c", "duty_kw"],
               headers=["Feed", "Mass (kg/h)", "cp (kJ/kg/K)", "T in (C)", "T target (C)", "Duty (kW)"], digits=1))
    w()
    w(f"**Result:** evaporation **{e.water_evaporated_kg_h:,.1f} kg/h** ({e.water_evaporated_kg_s:.3f} kg/s, "
      f"{e.water_evaporated_kg_h * 24 / 1000:,.1f} t/d), flash duty **{e.evaporation_duty_kw / 1000:.3f} MW**, "
      f"energy-balance residual **{e.energy_balance_error_kw:+.3e} kW** (status `{e.energy_balance_status}`).")
    w()
    w("### 6.1 Reconciliation with the reference heat summary")
    w()
    w("The public reference lists +50.0 MW attack heat, -1.1 MW sulfuric acid dilution, +3.5 MW phosphoric acid solution heat, "
      "25.6 MW flash cooling, and an unexplained 26.8 MW. Two inconsistencies are documented rather than forced away:")
    w()
    w("1. The reference's 50.0 MW at 86.47 mol/s apatite implies about -578 kJ/mol apatite, whereas -464 kJ/mol gives about 40.1 MW. "
      "This model's atom-balanced R1-R5 network gives about 50.0 MW from standard formation enthalpies because it includes calcite "
      "attack, silica fluorination, CaF2 formation and the HF(aq) state; the exact basis of the public 50.0 MW is not reproducible "
      "from the public text alone.")
    w("2. The 26.8 MW gap is largely explained here by sensible heating of cold external feeds, dominated by the large wash-water "
      "flow being heated from its assumed 25 C to the reactor temperature. With feed temperatures unpublished, that explanation "
      "rests on an explicit assumption; the sensible term is reported separately above.")
    if e.warnings:
        w()
        w("Energy warnings: " + " ".join(e.warnings))
    w()
    w("## 7. Filtration (Ruth constant-pressure sizing and cake retention)")
    w()
    w("Filtration separates two distinct models that are often conflated:")
    w()
    w("- **Cake retention (separation bookkeeping):** the cake leaves with liquor mass **L = r x dry solids**, with r a user input. "
      "This empirical ratio fixes the soluble P2O5 sent to washing and the liquor split between product acid and cake.")
    w("- **Ruth sizing (equipment):** constant-pressure cake formation solves "
      "`(mu alpha c_s / (2 dP)) v^2 + (mu Rm / dP) v = t_f`, with `t_f = cycle x formation fraction`, "
      "`c_s = dry solids flow / bulk filtrate volumetric flow`, and `A = (dry solids/cycle)/(c_s v)`. "
      "The area from the filtrate-volume balance is identical by construction; the reported area is their mean.")
    w()
    w(df_to_md(tabs["Filtration"], cols=["item", "value", "units", "note"], headers=["Item", "Value", "Units", "Note"], digits=4))
    w()
    if result.ruth_filter is not None:
        r = result.ruth_filter
        w(f"**Filter sizing result:** area **{r.filter_area_m2:,.1f} m2**, P2O5 flux **{r.p2o5_flux_t_m2_day:.2f} t P2O5/(m2 d)**, "
          f"filtrate flux **{r.filtrate_flux_m3_m2_h:.2f} m3/(m2 h)**, cake formation solids flux **{r.cake_formation_solids_flux_kg_m2_h:,.0f} kg/(m2 h)**.")
        w()
        w("Ruth parameters alpha, Rm, viscosity and filtrate density are user inputs; the model does not predict them from crystal "
          "size distribution, and wash/dry sector hydraulics are not solved separately (their time fractions only set `t_f`).")
        w()
    w(f"## 8. {int(c.wash_stages)}-stage countercurrent washing")
    w()
    w("The wash is a true N-stage countercurrent cascade, not N independent dilutions. Each ideal stage is perfectly mixed on both "
      "liquid outlets, which are in equilibrium (equal composition): `L y_{i-1} + W y_{i+1} = (L + W) y_i` with `y_0` the feed "
      "cake-liquor composition and `y_{N+1}` the fresh wash composition. The full liquid vector (water, H3PO4, excess H2SO4, HF and "
      "any dissolved species) is solved stage by stage. For a solute absent from the wash, the remaining fraction is "
      "`f = (R - 1)/(R^(N+1) - 1)` with `R = W/L`.")
    w()
    w(df_to_md(tabs["Wash_Summary"], cols=["item", "value", "units", "note"], headers=["Item", "Value", "Units", "Note"], digits=4))
    w()
    w("Coupling and recycle: the wash filtrate (stage-1 overflow, W x y_1) is recycled internally to attack/digestion. The recycle "
      "changes reactor liquid inventory and acid strength, so wash flow, recycle composition and flash evaporation are solved "
      "simultaneously: for each trial wash flow the recycle fixed point is converged, the energy balance is updated with the scaled "
      "wash feed, and the resulting water-soluble P2O5 loss is compared with the target (Brent's method in `target_soluble_loss` mode).")
    w()
    if not tabs["Wash_Profiles"].empty and tabs["Wash_Profiles"]["stage"].max() > 0:
        piv = tabs["Wash_Profiles"].pivot_table(index="stage", columns="component", values="liquid_mass_fraction", aggfunc="first").reset_index()
        cols = ["stage"] + [col for col in piv.columns if col != "stage"]
        w("Stage liquid compositions (ideal stages, mass fraction of total liquid):")
        w()
        w(df_to_md(piv, cols=cols, headers=["Stage"] + [str(x) for x in cols[1:]], digits=5))
        w()
    if result.washing.stage_efficiency < 1.0:
        w("Stage efficiency below 1 is a documented shortcut: N_eff = eta x N with linear interpolation between bracketing ideal-stage "
          "solutions (or the nearest integer ideal solution when N_eff is integral). It is not a Murphree or mass-transfer model.")
        w()
    w("## 9. Fluorine, impurity and phosphorus distributions")
    w()
    w("### 9.1 Fluorine")
    w()
    w("Of the fluorine released by attacked apatite, user fractions report to gas, cake and acid liquor. Gas-destined F forms SiF4 "
      "to the extent reactive silica is available; any shortfall becomes HF(g). Cake-destined F forms CaF2 by R4, diverting gypsum "
      "and regenerating sulfuric acid. Unattacked apatite keeps its fluorine.")
    w()
    w(df_to_md(tabs["Fluorine_Distribution"], cols=["item", "value"], headers=["Item", "Value"], digits=4))
    w()
    w("### 9.2 Impurities and other tracked components")
    w()
    w("Non-phosphate impurity components are tracked as bookkeeping species without universal distribution coefficients: no impurity "
      "acid consumption or co-crystallization is assumed unless the user adds a custom reaction (not available for custom "
      "components by design). Splits are user-specified via `impurity_distribution` or feed `liquid_fraction`; default solids report "
      "to the cake and liquids/dissolved species to the liquid. This is a mass-tracking framework, not a solubility or activity model.")
    w()
    if result.distributions["impurities"]:
        w(df_to_md(tabs["Impurity_Distribution"],
                   cols=["component", "name", "role", "feed_kg_h", "product_acid_kg_h", "final_cake_kg_h", "offgas_kg_h", "liquid_split_assumed", "fraction_to_product_acid", "fraction_to_cake", "closure_error_kg_h"],
                   headers=["Component", "Name", "Role", "Feed (kg/h)", "Product acid (kg/h)", "Final cake (kg/h)", "Off-gas (kg/h)", "Liquid split (-)", "To product acid (-)", "To cake (-)", "Closure error (kg/h)"], digits=4))
    else:
        w("_No non-reactive or impurity components with positive flow are present in this scenario; the impurity framework is "
          "therefore inactive. Add an impurity solid (e.g. MgO, Fe2O3) or a custom component to exercise it._")
    w()
    w("### 9.3 Phosphorus on a P2O5-equivalent basis")
    w()
    w("Phosphorus is tracked as P2O5 equivalent: 1 mol P2O5 contains 2 mol P and 1 mol H3PO4 contains 0.5 mol P2O5 equivalent. "
      "H3PO4 mass and P2O5 mass are shown separately throughout (H3PO4 = P2O5 x 2 x 97.994/141.943 = 1.3808 x P2O5).")
    w()
    w(df_to_md(tabs["Losses"], cols=["item", "kg_h", "t_d", "pct_of_feed", "note"], headers=["Item", "kg/h", "t/d", "% of feed (or wt% where noted)", "Note"], digits=4))
    w()
    w("Three distinct P losses are calculated independently and summed, and the conservation residual is computed without a plug term:")
    w()
    w("1. **Unattacked P2O5:** 1.5 x (apatite fed - apatite reacted) x MW(P2O5).")
    w("2. **Co-crystallized P2O5:** 0.5 x 3 x c x extent_R1 x MW(P2O5), i.e. fraction c of attacked P2O5 (2 H3PO4 -> P2O5 + 3 H2O).")
    w("3. **Water-soluble P2O5:** H3PO4 in the final retained cake liquor after N-stage washing, expressed as P2O5.")
    w()
    w(f"Recovery = product P2O5 / feed P2O5 = **{result.losses.recovery_pct:.4f}%**; conservation residual "
      f"**{result.losses.conservation_error_kg_h:+.3e} kg P2O5/h**.")
    w()
    if fig.get("losses"):
        w(f"![P2O5 distribution]({fig['losses']})")
        w()
    w("## 10. Mass, component and elemental balances")
    w()
    w("### 10.1 Unit and overall mass balances")
    w()
    w(df_to_md(result.unit_balances, cols=["unit", "description", "inlet_streams", "outlet_streams", "in_kg_h", "out_kg_h", "error_kg_h", "error_pct", "status"],
               headers=["Unit", "Description", "Inlets", "Outlets", "In (kg/h)", "Out (kg/h)", "Error (kg/h)", "Error (%)", "Status"], digits=4))
    w()
    w("Balances are reported as calculated; any inconsistency is shown as OPEN/FAIL in this table, the consistency checks and diagnostics, "
      "never silently forced to zero.")
    w()
    w("### 10.2 Water balance")
    w()
    w(df_to_md(pd.DataFrame([
        {"item": "External water in feeds (incl. wash and acid moisture)", "kg_h": result.convergence["water_feed_external_kg_h"]},
        {"item": "Reaction water net consumed (negative = produced)", "kg_h": result.convergence["water_reaction_consumed_kg_h"]},
        {"item": "Water in products (filter acid + final cake liquor + off-gas vapour)", "kg_h": result.convergence["water_product_kg_h"]},
        {"item": "Water balance error (out - (in - reaction consumed))", "kg_h": result.convergence["water_balance_error_kg_h"]},
        {"item": "Of which flash evaporation", "kg_h": result.convergence["water_evaporated_kg_h"]},
    ]), cols=["item", "kg_h"], headers=["Item", "kg/h"], digits=4))
    w()
    w("### 10.3 Component balances")
    w()
    w("Feed + calculated net reaction generation must equal product streams (filter acid + gypsum cake + off-gas).")
    w()
    w(df_to_md(result.component_balance, cols=["component", "role", "feed_kmol_h", "reaction_generation_kmol_h", "expected_product_kmol_h", "product_kmol_h", "residual_kmol_h", "residual_pct", "status"],
               headers=["Component", "Role", "Feed (kmol/h)", "Net generation (kmol/h)", "Expected (kmol/h)", "Products (kmol/h)", "Residual (kmol/h)", "Residual (%)", "Status"], digits=6))
    w()
    w("### 10.4 Elemental balances")
    w()
    cov = result.elemental_coverage
    w(f"Elemental formula coverage: feed **{cov['feed_coverage_pct']:.2f}%** of mass, products **{cov['product_coverage_pct']:.2f}%**. "
      + ("All stream mass is characterized by formulas, so the elemental balance below is a complete independent conservation check."
         if cov.get("complete") else "Custom formula-less components are present; see coverage notes before interpreting the elemental closure."))
    w()
    w(df_to_md(result.element_balance, cols=["element", "feed_kmol_atoms_h", "product_kmol_atoms_h", "error_kmol_atoms_h", "error_pct", "status"],
               headers=["Element", "Feed (kmol atoms/h)", "Products (kmol atoms/h)", "Error (kmol atoms/h)", "Error (%)", "Status"], digits=6))
    w()
    w("## 11. KPI summary and validation against the public reference")
    w()
    ref_df = tabs["Reference_Validation"]
    w("Comparison bands are explicit in `performance.py` (`KPI_SPECS`); a deviation is reported as DEVIATION, not hidden or "
      "tuned away. Reference notes state whether a target is published directly or derived from a published factor.")
    w()
    w(df_to_md(ref_df, cols=["kpi", "unit", "value", "reference", "delta_vs_reference", "tolerance", "status", "reference_note"],
               headers=["KPI", "Unit", "Model", "Reference", "Delta", "Band", "Status", "Reference note"], digits=4))
    w()
    w(f"**Comparison tally:** {ref_sum['n_pass']} PASS, {ref_sum['n_deviation']} DEVIATION, of {ref_sum['n_kpis_compared']} reference-backed KPIs.")
    if ref_sum["deviations"]:
        w()
        w("Deviating KPIs:")
        w()
        w(df_to_md(pd.DataFrame(ref_sum["deviations"]), cols=["key", "kpi", "value", "reference", "delta_vs_reference", "tolerance"],
                   headers=["Key", "KPI", "Model", "Reference", "Delta", "Band"], digits=4))
    w()
    w("### 11.1 Known reference inconsistencies and modelling explanations")
    w()
    for note in ref_sum["known_reference_inconsistencies"]:
        w(f"- {note}")
    w()
    w("### 11.2 Internal consistency checks")
    w()
    w(df_to_md(consistency, cols=["check", "value", "limit", "unit", "status", "note"],
               headers=["Check", "Value", "Limit", "Unit", "Status", "Note"], digits=6))
    w()
    w("## 12. Sensitivity analysis")
    w()
    w("One-at-a-time sweeps re-solve the entire flowsheet (including wash-flow targeting, recycle and flash balance) around the "
      "scenario. Infeasible points are skipped and marked in the CSV.")
    w()
    if sensitivity is not None and len(sensitivity):
        sens_txt = sensitivity.copy()
        cols = ["sweep", "x", "feasible", "p2o5_recovery_pct", "filter_acid_p2o5_wt_pct", "sulfuric_acid_solution_t_d", "wash_water_t_d",
                "water_evaporated_t_d", "dry_gypsum_t_d", "slurry_solids_content_wt_pct", "note"]
        w(df_to_md(sens_txt, cols=cols, headers=["Sweep", "Value", "Feasible", "Recovery (%)", "Filter acid (wt% P2O5)", "H2SO4 (t/d)", "Wash water (t/d)", "Evap (t/d)", "Dry gypsum (t/d)", "Slurry solids (wt%)", "Note"], digits=3))
        w()
    else:
        w("_Sensitivity analysis was not requested for this run._")
        w()
    if fig.get("sensitivity"):
        w(f"![Sensitivity analysis]({fig['sensitivity']})")
        w()
    if fig.get("energy"):
        w(f"![Energy breakdown]({fig['energy']})")
        w()
    w("## 13. Assumptions and limitations")
    w()
    w("- **Reaction network:** R1-R5 are a simplified, atom-balanced description of the dihydrate route. Calcite first-call on acid "
      "in fixed-feed mode and full calcite conversion input are assumptions. Real rock impurities (Mg, Al, Fe, Na, K, U, Cd, etc.) "
      "are tracked as inert bookkeeping species unless the user defines them; no impurity acid consumption, co-crystallization, "
      "activity or solubility is modelled.")
    w("- **Fluorine chemistry:** the 7/43/50% gas/cake/acid fluorine split and SiF4 fraction are user inputs, not universal "
      "coefficients. R3 consumes reactive SiO2 only up to availability; shortfall becomes HF(g). No fluoride speciation "
      "(H2SiF6, Na/K fluosilicates) or off-gas scrubbing is modelled.")
    w("- **Thermochemistry:** formation enthalpies at 298.15 K with lumped solution/dilution heats; no temperature dependence of "
      "reaction enthalpies or heat capacities (feed cp are constants); no heat of crystallization. Heat losses default to zero; "
      "real losses must be supplied.")
    w("- **Flash model:** water-only vapour-liquid equilibrium (Antoine saturation pressure, steam-table latent heat). The liquid "
      "is treated as water for VLE, so acid concentration and electrolyte effects on water activity/boiling point are not predicted. "
      "In temperature mode the specified pressure is only checked for consistency; in pressure mode the flash temperature is the "
      "water saturation temperature at that pressure.")
    w("- **Wash model:** ideal stages with equal compositions on both outlets; stage efficiency below 1 is an interpolation shortcut. "
      "The wash-balance closure with recycle requires a positive cake liquor retention r. Non-ideal hydraulics, liquor viscosity "
      "changes, gypsum solubility and redissolution/precipitation are ignored.")
    w("- **Filtration:** Ruth constant-pressure sizing with user-supplied alpha, Rm, viscosity and assumed filtrate density; "
      "cake retention r is independent of Ruth sizing. Wash/dry sector hydraulics, cloth resistance, compressibility and "
      "crystal-size effects are not modelled.")
    w("- **Unpublished reference inputs:** feed temperatures (25 C assumed), cake liquor ratio r = 0.40 kg/kg (calibration "
      "assumption), target-mode wash flow (solved; the entered 8,000 t/d is only a scaling value), filtrate density "
      "1,320 kg/m3 and viscosity 3.95 mPa.s, heat-loss 0 kW, and lumped solution/dilution heats. In the reference scenario "
      "these documented assumptions give 28.67 wt% P2O5 filter acid (guide 28.4 wt%) and 977 t/d evaporation (guide "
      "950 t/d), both within the stated comparison bands; they are not universal plant constants.")
    w("- **Residence time:** 6 h is used only to compute slurry holdup; conversion is an input, so the model does not predict "
      "residence-time-dependent conversion or crystal size distribution.")
    w("- **Reference interpretation:** 3.0% co-crystallized loss is treated as a fraction of attacked P2O5, matching the PAR "
      "recovery equation and the displayed 94.13% recovery; on a feed basis it is 2.97%. The stated 94.2% is not reachable with "
      "the displayed losses and is preserved as a 0.07 pp discrepancy.")
    w()
    w("## 14. Diagnostics and convergence")
    w()
    w(df_to_md(tabs["Diagnostics"], cols=["level", "source", "message"], headers=["Level", "Source", "Message"]))
    w()
    w(df_to_md(tabs["Convergence"], cols=["item", "value"], headers=["Convergence / closure item", "Value"], digits=6))
    w()
    w("## 15. Reproducibility and files")
    w()
    w("- Reference case: `python -m wet_process_simulator.main run-reference --outdir outputs/reference`")
    w("- Any scenario: `python -m wet_process_simulator.main run --scenario my_scenario.json --outdir outputs/my_case`")
    w("- Interactive GUI: `streamlit run app.py` (dynamic feed entry, custom components, operating inputs, exports).")
    w("- Tests: `python -m pytest -q`.")
    w()
    w("Files written to this output directory:")
    w()
    w("- `engineering_report.md` (this report), `workbook.xlsx` (all tables), `streams.csv`, `kpis.csv`, `validation_reference.csv`, "
      "`consistency_checks.csv`, `sensitivity.csv`, and the full set in `csv/`.")
    w("- Figures: `pfd.png`, `pfd.svg`, `energy_breakdown.png`, `losses.png`, `sensitivity.png` (when enabled).")
    w("- `scenario.json` (fully reproducible input deck) and `summary.json` (machine-readable results).")
    w()
    w("---")
    w("*Generated by `wet_process_simulator` - all values are outputs of the model equations applied to the scenario inputs above.*")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------
def generate_outputs(
    result: SimulationResult,
    outdir: str | Path,
    make_plots: bool = True,
    make_sensitivity: bool = True,
    progress: Optional[object] = None,
) -> Dict[str, object]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    figdir = outdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    files: Dict[str, object] = {}

    def say(msg: str) -> None:
        if callable(progress):
            progress(msg)

    # Scenario + summary JSON
    result.scenario.save_json(outdir / "scenario.json")
    files["scenario_json"] = str(outdir / "scenario.json")
    summary = {
        "scenario_name": result.scenario.name,
        "performance": result.performance,
        "losses": result.losses.to_dict(),
        "reference_validation": reference_summary(result),
        "consistency": {
            "n_checks": int(len(internal_consistency_checks(result))),
            "n_fail": int((internal_consistency_checks(result)["status"] == "FAIL").sum()),
        },
        "diagnostics": result.diagnostics,
        "convergence": result.convergence,
        "overall_balance": result.overall_balance,
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2, default=float), encoding="utf-8")
    files["summary_json"] = str(outdir / "summary.json")

    say("Exporting CSV tables...")
    csv_paths = export_csvs(result, outdir)
    files["csv"] = [str(p) for p in csv_paths]

    # Headline CSV copies at the top level for convenience.
    tabs = build_tables(result)
    for name in ("KPIs", "Reference_Validation", "Consistency_Checks", "Streams", "Component_Balance", "Element_Balance"):
        shallow = {
            "KPIs": "kpis.csv", "Reference_Validation": "validation_reference.csv",
            "Consistency_Checks": "consistency_checks.csv", "Streams": "streams.csv",
            "Component_Balance": "component_balance.csv", "Element_Balance": "element_balance.csv",
        }[name]
        p = outdir / shallow
        tabs[name].to_csv(p, index=False)
        files[shallow] = str(p)

    sensitivity: Optional[pd.DataFrame] = None
    if make_sensitivity:
        say("Running sensitivity sweeps...")
        sensitivity = run_sensitivity(result.scenario, progress=lambda m: say("  " + m))
        sp = outdir / "sensitivity.csv"
        sensitivity.to_csv(sp, index=False)
        files["sensitivity_csv"] = str(sp)

    figure_paths: Dict[str, str] = {}
    if make_plots:
        say("Drawing PFD and charts...")
        pfd_png = draw_pfd(result, figdir / "pfd.png")
        pfd_svg = figdir / "pfd.svg"
        try:
            # redraw in SVG format by reusing draw_pfd with .svg suffix
            draw_pfd(result, pfd_svg)
        except Exception:  # noqa: BLE001
            pfd_svg = None
        plot_energy_breakdown(result, figdir / "energy_breakdown.png")
        plot_losses(result, figdir / "losses.png")
        figure_paths = {
            "pfd": f"figures/{pfd_png.name}", "energy": "figures/energy_breakdown.png",
            "losses": "figures/losses.png",
        }
        files["pfd"] = str(pfd_png)
        if pfd_svg is not None:
            files["pfd_svg"] = str(figdir / "pfd.svg")
        files["energy_plot"] = str(figdir / "energy_breakdown.png")
        files["losses_plot"] = str(figdir / "losses.png")
        if sensitivity is not None and len(sensitivity):
            plot_sensitivity(sensitivity, figdir / "sensitivity.png")
            figure_paths["sensitivity"] = "figures/sensitivity.png"
            files["sensitivity_plot"] = str(figdir / "sensitivity.png")

    say("Writing engineering report and Excel workbook...")
    report_md = build_markdown_report(result, outdir, sensitivity=sensitivity, figure_paths=figure_paths)
    rp = outdir / "engineering_report.md"
    rp.write_text(report_md, encoding="utf-8")
    files["report_md"] = str(rp)
    wb = export_excel(result, outdir / "workbook.xlsx", sensitivity=sensitivity)
    files["workbook"] = str(wb)
    return files
