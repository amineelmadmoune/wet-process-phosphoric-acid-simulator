"""KPI definitions, reference targets and report-ready performance tables."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

import pandas as pd


@dataclass(frozen=True)
class KpiSpec:
    key: str
    label: str
    unit: str
    category: str
    reference_value: Optional[float]
    tolerance: Optional[float]
    tolerance_kind: str          # "abs" or "rel" (relative to reference)
    reference_note: str = ""


# Reference targets from the public MaximaLabs wet-process phosphoric acid
# dihydrate guide (1,500 t/d P2O5 line).  Some targets are only published as
# rounded factors (e.g. 4.79 t dry gypsum / t P2O5); derived daily values use
# the published 1,500 t/d basis.  Tolerances are explicit comparison bands
# chosen for an illustrative reference, not guaranteed plant performance.
KPI_SPECS: List[KpiSpec] = [
    KpiSpec("rock_consumption_t_d", "Phosphate rock feed", "t/d", "Feed", 4830.0, 5.0, "abs",
            "4,830 t/d; 78% fluorapatite / 13% calcite / 9% silica."),
    KpiSpec("p2o5_feed_t_d", "P2O5 in rock feed (calculated from minerals)", "t/d", "Feed", None, None, "abs",
            "Guide quotes 33 wt% P2O5 (rounded); normative 78/13/9 mineral composition gives 32.93 wt%."),
    KpiSpec("sulfuric_acid_solution_t_d", "Sulfuric acid feed (98 wt%)", "t/d", "Feed", 4285.7, 0.03, "rel",
            "Derived 4,285.7 t/d from 2.80 t pure H2SO4/t P2O5 at 98 wt%; target 2.5% sulfate excess."),
    KpiSpec("sulfuric_acid_pure_t_d", "Pure H2SO4 feed (100% basis)", "t/d", "Feed", 4200.0, 0.03, "rel",
            "2.80 t H2SO4/t P2O5 x 1,500 t/d."),
    KpiSpec("actual_sulfate_excess_pct", "Sulfate excess (actual, after CaF2 credit)", "%", "Feed", 2.5, 0.05, "abs",
            "2.5% above net stoichiometric demand."),
    KpiSpec("p2o5_product_t_d", "P2O5 in filter acid", "t/d", "Product", 1500.0, 0.02, "rel",
            "Guide states ~1,500 t/d P2O5."),
    KpiSpec("filter_acid_flow_t_d", "Filter acid mass flow", "t/d", "Product", 5281.7, 0.04, "rel",
            "Derived 1,500 / 0.284 = 5,281.7 t/d; feed temperatures/pressure unpublished."),
    KpiSpec("filter_acid_p2o5_wt_pct", "Filter acid strength (P2O5 basis)", "wt%", "Product", 28.4, 0.6, "abs",
            "Guide states 28.4 wt% P2O5 filter acid."),
    KpiSpec("filter_acid_h3po4_wt_pct", "Filter acid as H3PO4", "wt%", "Product", 39.21, 0.8, "abs",
            "Equivalent 28.4 wt% P2O5 x (97.994/71.0) = 39.21 wt% H3PO4; not an independent guide number."),
    KpiSpec("p2o5_recovery_pct", "P2O5 recovery", "%", "Recovery", 94.2, 0.15, "abs",
            "Guide states 94.2%; displayed flows give 94.11% and the PAR loss formula gives 94.13%."),
    KpiSpec("unattacked_loss_pct_feed", "Unattacked P2O5 loss", "% of feed", "Losses", 1.0, 0.05, "abs",
            "1.0% of feed P2O5 (1 - attack efficiency)."),
    KpiSpec("cocrystallized_loss_pct_attacked", "Co-crystallized P2O5 loss", "% of attacked", "Losses", 3.0, 0.05, "abs",
            "3.0% of attacked P2O5 (2.97% of feed at X = 0.99)."),
    KpiSpec("water_soluble_loss_pct_feed", "Water-soluble P2O5 loss", "% of feed", "Losses", 1.9, 0.02, "abs",
            "1.9% of feed P2O5 left in washed cake liquor."),
    KpiSpec("gypsum_factor_t_per_t_p2o5", "Dry gypsum factor", "t/t P2O5", "Gypsum", 4.79, 0.07, "abs",
            "4.79 t dry gypsum per t P2O5 product."),
    KpiSpec("dry_gypsum_t_d", "Dry gypsum production (at model product rate)", "t/d", "Gypsum", 7185.0, 0.03, "rel",
            "Derived 4.79 x 1,500 = 7,185 t/d; the public figure is a rounded factor, not a daily rate."),
    KpiSpec("slurry_solids_content_wt_pct", "Slurry solids at filtration", "wt%", "Reactor", 48.0, 1.5, "abs",
            "Guide specifies 48 wt% slurry solids; not enforced, reported as a check."),
    KpiSpec("slurry_holdup_t", "Slurry holdup at 6 h residence", "t", "Reactor", None, None, "abs",
            "Computed from slurry mass flow x 6 h; guide states 6 h residence."),
    KpiSpec("water_evaporated_t_d", "Flash water evaporation", "t/d", "Energy", 950.4, 0.10, "rel",
            "Reference 11.0 kg/s = 950.4 t/d; derived from flash energy balance."),
    KpiSpec("flash_cooling_duty_mw", "Flash cooling duty", "MW", "Energy", 25.6, 0.12, "rel",
            "Guide reports 25.6 MW flash cooling; calculated from latent heat and evaporation."),
    KpiSpec("reaction_heat_mw", "Reaction heat release", "MW", "Energy", 50.0, 0.03, "rel",
            "Guide reports 50.0 MW; formation-enthalpy network gives ~50.0 MW with SiO2/CaF2/CaCO3 reactions at 298 K."),
    KpiSpec("net_heat_available_mw", "Net heat after sensible heating, dilution and losses", "MW", "Energy", 26.8, 0.20, "rel",
            "Guide's 50.0 - 1.1 + 3.5 - 25.6 = 26.8 MW unexplained term; here it is explained by feed sensible heat."),
    KpiSpec("filter_area_m2", "Filter area (Ruth sizing)", "m2", "Filtration", 230.8, 0.15, "rel",
            "Derived 1,500 / 6.5 = 230.8 m2; guide rounds to 230 m2."),
    KpiSpec("filter_p2o5_flux_t_m2_day", "Filtration P2O5 flux", "t/(m2 d)", "Filtration", 6.5, 0.15, "rel",
            "Guide states ~6.5 t P2O5/(m2 d); Ruth parameters alpha, Rm, viscosity are inputs."),
    KpiSpec("gypsum_cake_moisture_wt_pct", "Final cake moisture (liquor mass fraction)", "wt%", "Gypsum", None, None, "abs",
            "Model input cake liquor ratio 0.40 kg/kg dry solids gives 28.6 wt%; guide does not publish cake moisture."),
]


def kpi_table(performance: Dict[str, float], reference_rows: Optional[Dict[str, float]] = None) -> pd.DataFrame:
    """Build a tidy KPI table, optionally with reference comparison columns."""
    rows: List[dict] = []
    for spec in KPI_SPECS:
        if spec.key not in performance:
            continue
        val = float(performance[spec.key])
        row = {
            "category": spec.category, "key": spec.key, "kpi": spec.label, "unit": spec.unit,
            "value": val, "reference": spec.reference_value, "reference_note": spec.reference_note,
        }
        if spec.reference_value is not None:
            tol = spec.tolerance or 0.0
            band = tol if spec.tolerance_kind == "abs" else abs(spec.reference_value) * tol
            row["delta_vs_reference"] = val - spec.reference_value
            row["tolerance"] = band
            row["status"] = "PASS" if abs(val - spec.reference_value) <= band + 1e-12 else "DEVIATION"
        else:
            row["delta_vs_reference"] = float("nan")
            row["tolerance"] = float("nan")
            row["status"] = "INFO"
        rows.append(row)
    return pd.DataFrame(rows)


def fmt_value(value: float, digits: int = 2) -> str:
    if value is None:
        return "n/a"
    try:
        if value != value:  # NaN
            return "n/a"
    except TypeError:
        return str(value)
    return f"{value:,.{digits}f}"


def headline_kpis(performance: Dict[str, float]) -> List[tuple]:
    """Short list of headline (label, value, unit) tuples for GUI and reports."""
    return [
        ("Rock feed", performance.get("rock_consumption_t_d", float("nan")), "t/d"),
        ("P2O5 product", performance.get("p2o5_product_t_d", float("nan")), "t/d"),
        ("Filter acid strength", performance.get("filter_acid_p2o5_wt_pct", float("nan")), "wt% P2O5"),
        ("P2O5 recovery", performance.get("p2o5_recovery_pct", float("nan")), "%"),
        ("Dry gypsum", performance.get("dry_gypsum_t_d", float("nan")), "t/d"),
        ("Sulfuric acid (98 wt%)", performance.get("sulfuric_acid_solution_t_d", float("nan")), "t/d"),
        ("Wash water", performance.get("wash_water_t_d", float("nan")), "t/d"),
        ("Flash evaporation", performance.get("water_evaporated_t_d", float("nan")), "t/d"),
        ("Flash duty", performance.get("flash_cooling_duty_mw", float("nan")), "MW"),
        ("Mass balance error", performance.get("mass_balance_error_kg_h", float("nan")), "kg/h"),
    ]
