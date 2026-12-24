"""Reference comparison and internal-consistency validation."""

from __future__ import annotations

from typing import Dict, List

import pandas as pd

from .flowsheet import SimulationResult
from .performance import KPI_SPECS, kpi_table


def compare_to_reference(result: SimulationResult) -> pd.DataFrame:
    """Compare calculated KPIs against the public MaximaLabs reference case.

    The table keeps deviations visible: a DEVIATION row is not hidden or
    back-fitted.  Tolerances are explicit comparison bands (see KPI_SPECS).
    """
    df = kpi_table(result.performance)
    df.insert(0, "model", "dihydrate simulator")
    return df


def internal_consistency_checks(result: SimulationResult) -> pd.DataFrame:
    """Independent closure/consistency checks that must hold for any scenario."""
    rows: List[dict] = []

    def add(check: str, value: float, limit: float, unit: str, note: str = "") -> None:
        passed = (value == value) and abs(value) <= limit
        rows.append({
            "check": check, "value": value, "limit": limit, "unit": unit,
            "status": "PASS" if passed else "FAIL", "note": note,
        })

    ob = result.overall_balance
    add("Overall mass balance error", ob["error_kg_h"], max(1e-3, 1e-7 * ob["in_kg_h"]), "kg/h",
        "External feeds vs product acid + gypsum cake + off-gas.")
    for _, row in result.unit_balances.iterrows():
        if "Overall" in str(row["unit"]):
            continue
        add(f"Unit mass balance: {row['unit']}", float(row["error_kg_h"]),
            max(1e-3, 1e-7 * max(1.0, float(row["in_kg_h"]))), "kg/h", str(row["outlet_streams"]))
    # Component residuals after reaction generation.
    comp_open = result.component_balance.loc[result.component_balance["status"] != "CLOSED"]
    max_comp = float(result.component_balance["residual_kmol_h"].abs().max()) if len(result.component_balance) else 0.0
    # Tolerance is absolute but tiny: 1e-4 kmol/h = 0.1 mol/h on flows of
    # thousands of kmol/h (relative ~1e-9), consistent with the recycle and
    # wash fixed-point convergence tolerance.
    add("Max component-balance residual", max_comp, 1e-4, "kmol/h",
        f"{len(comp_open)} component(s) outside numerical tolerance (limit 0.1 mol/h; relative ~1e-10 of plant flows).")
    # Elemental balances only for fully characterized feeds/products.
    if result.elemental_coverage.get("complete", False):
        max_el = float(result.element_balance["error_kmol_atoms_h"].abs().max()) if len(result.element_balance) else 0.0
        add("Max elemental-balance residual", max_el, 1e-4, "kmol atoms/h",
            "Only meaningful when all feed/product components have formulas; limit 0.1 mol atoms/h.")
    else:
        rows.append({
            "check": "Elemental balance residual", "value": float("nan"), "limit": float("nan"), "unit": "kmol atoms/h",
            "status": "INFO",
            "note": "Some components have no molecular formula (custom pseudo-components); "
                    "mass/component closures remain valid, elemental coverage is reported separately.",
        })
    # Phosphorus (P2O5-equivalent) closure.
    pbal = result.distributions["p2o5_balance"]
    add("P2O5 accounting closure (product + losses - feed)", float(pbal["error_kg_h"]),
        max(1e-3, 1e-6 * max(1.0, float(pbal["input_kg_h"]))), "kg P2O5/h",
        "Unattacked + co-crystallized + water-soluble + other cake P vs product acid.")
    # Fluorine closure.
    fd = result.distributions["fluorine"]
    add("Fluorine elemental closure", float(fd["fluorine_balance_error_kmol_f_h"]),
        max(1e-6, 1e-6 * max(1.0, float(fd["fluorine_feed_kmol_f_h"]))), "kmol F/h",
        "F feed = F in acid + final cake + off-gas.")
    # Impurity closure.
    imp = result.distributions.get("impurity_closure", {})
    add("Impurity / inert component closure", float(imp.get("max_abs_error_kg_h", 0.0)), 1e-4, "kg/h",
        "All non-reactive components are tracked to product acid, cake or off-gas.")
    # Energy closure.
    add("Energy balance residual", result.energy.energy_balance_error_kw, 1e-4, "kW",
        f"Status: {result.energy.energy_balance_status}.")
    # Wash residual.
    ws = result.wash_calculation
    if ws.get("mode") == "target_soluble_loss":
        add("Wash flow targeting residual", float(ws.get("residual_kg_p2o5_h", 0.0)), 0.01, "kg P2O5/h",
            "Brent solve on water-soluble P2O5 loss target.")
    add("Wash recycle fixed-point residual", float(result.convergence["inner_recycle_scaled_residual"]), 1e-7, "(-)",
        "Scaled maximum recycle mole-flow residual.")
    # Water balance.
    add("Water balance error", float(result.convergence["water_balance_error_kg_h"]), 1e-2, "kg/h",
        "External water in - reaction water consumed vs water in products + flash vapour.")
    # Ruth equation check.
    if result.ruth_filter is not None:
        r = result.ruth_filter
        t_ruth = r.ruth_a_s_per_m2 * r.filtrate_volume_per_area_m3_m2 ** 2 + r.ruth_b_s_per_m * r.filtrate_volume_per_area_m3_m2
        add("Ruth equation residual (t(v) - t_formation)", t_ruth - r.formation_time_s, 1e-6, "s",
            "Substituting the solved v back into the Ruth equation.")
    return pd.DataFrame(rows)


def reference_summary(result: SimulationResult) -> Dict[str, object]:
    """Narrative + numbers explaining reference agreement and known gaps."""
    comp = compare_to_reference(result)
    ref_rows = comp[comp["reference"].notna()]
    deviations = ref_rows[ref_rows["status"] == "DEVIATION"]
    return {
        "n_kpis_compared": int(len(ref_rows)),
        "n_pass": int((ref_rows["status"] == "PASS").sum()),
        "n_deviation": int(len(deviations)),
        "deviations": deviations[["key", "kpi", "unit", "value", "reference", "delta_vs_reference", "tolerance"]].to_dict("records"),
        "known_reference_inconsistencies": [
            "Stated recovery 94.2% vs displayed-flow 94.11% and PAR-equation 94.13%. Interpreting the 3.0% "
            "co-crystallized loss as a fraction of ATTACKED P2O5 gives losses of 1.00 + 2.97 + 1.90 = 5.87% "
            "and recovery 94.13%. Adding 3.0% on a feed basis would give 5.90% / 94.10%. The model preserves "
            "94.13%; the gap to the stated 94.2% is 0.07 percentage points and is not forced closed.",
            "Guide's 50.0 MW attack heat is larger than the ~40.1 MW implied by -464 kJ/mol apatite at 86.47 mol/s. "
            "The model's formation-enthalpy network (R1-R5) gives ~50.0 MW, consistent with the guide's stated heat; "
            "the public heat breakdown is not internally reproducible without the undisclosed heat basis.",
            "The guide's 26.8 MW 'unexplained' heat term is largely explained here by sensible heating of cold feeds "
            "(mainly ~8,300 t/d wash water from 25 to 75 C); assumed feed temperatures are documented inputs.",
            "Rock feed is quoted as 33 wt% P2O5, but the normative 78/13/9 minerals give 32.93 wt% P2O5; "
            "the model derives P2O5 from the entered minerals/formulas rather than forcing 33%.",
            "The guide's gypsum factor is 4.79 t dry gypsum per t P2O5, which gives ~7,185 t/d at 1,500 t/d P2O5 "
            "(about 4,790 t/d would be a factor misread as a daily flow). The model reproduces the factor "
            "(4.7908 t/t) and scales daily gypsum with its calculated 1,497 t/d P2O5 product, giving 7,173 t/d.",
            "Unpublished inputs (feed temperatures, flash pressure consistency, cake liquor ratio, wash water flow "
            "in target mode, filtrate density/viscosity, heat-loss and dilution heats) are explicit assumptions; "
            "the 28.67 wt% vs 28.4 wt% filter acid strength is within the 0.6 pp comparison band and reflects them.",
        ],
    }
