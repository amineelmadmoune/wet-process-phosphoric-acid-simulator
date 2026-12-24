"""Stoichiometric reactor wrapper and reaction-table helpers.

The core extent calculation lives in :mod:`reactions`; this module exposes it
under the reactor/unit name used by the flowsheet and turns the result into
report-ready tables (extent, conversion, limiting reactant, product yields).
"""

from __future__ import annotations

from typing import Dict, List, Mapping

import pandas as pd

from .components import ComponentRegistry
from .inputs import OperatingConditions
from .reactions import REACTIONS, ReactionResult, compute_reactions


def solve_reactor(
    base_feed_moles: Mapping[str, float],
    acid_feed_moles: Mapping[str, float],
    conditions: OperatingConditions,
    registry: ComponentRegistry,
) -> ReactionResult:
    """Solve the conversion-based stoichiometric reactor network."""
    return compute_reactions(base_feed_moles, acid_feed_moles, conditions, registry)


def reaction_table(result: ReactionResult, registry: ComponentRegistry) -> pd.DataFrame:
    """One row per reaction with extent, conversion basis, enthalpy and duty."""
    rows: List[dict] = []
    for spec in REACTIONS:
        ext = result.extents_kmol_h.get(spec.key, 0.0)
        dh = result.reaction_enthalpies_kj_mol.get(spec.key, 0.0)
        heat = result.reaction_heat_kw.get(spec.key, 0.0)
        rows.append({
            "reaction": spec.key, "name": spec.name, "equation": spec.equation,
            "extent_kmol_h": ext, "extent_kmol_d": ext * 24.0,
            "delta_h_298_kj_per_mol": dh, "heat_release_mw": heat / 1000.0,
            "basis": spec.basis, "provenance": spec.provenance,
        })
    return pd.DataFrame(rows)


def reactant_conversion_table(result: ReactionResult, registry: ComponentRegistry) -> pd.DataFrame:
    """Conversion, limiting-reactant and residual table for reactive feed species."""
    rows = [
        {
            "reactant": "fluorapatite", "reaction": "R1", "fed_kmol_h": result.apatite_fed_kmol_h,
            "reacted_kmol_h": result.apatite_reacted_kmol_h,
            "residual_kmol_h": result.apatite_unreacted_kmol_h,
            "fed_kg_h": result.apatite_fed_kmol_h * registry.mw("fluorapatite"),
            "residual_kg_h": result.apatite_unreacted_kmol_h * registry.mw("fluorapatite"),
            "conversion_fraction": (result.apatite_reacted_kmol_h / result.apatite_fed_kmol_h
                                    if result.apatite_fed_kmol_h > 0 else 0.0),
            "limiting_reactant": result.limiting_reactant_r1,
        },
        {
            "reactant": "calcite", "reaction": "R2", "fed_kmol_h": result.calcite_fed_kmol_h,
            "reacted_kmol_h": result.calcite_reacted_kmol_h,
            "residual_kmol_h": result.calcite_unreacted_kmol_h,
            "fed_kg_h": result.calcite_fed_kmol_h * registry.mw("calcite"),
            "residual_kg_h": result.calcite_unreacted_kmol_h * registry.mw("calcite"),
            "conversion_fraction": (result.calcite_reacted_kmol_h / result.calcite_fed_kmol_h
                                    if result.calcite_fed_kmol_h > 0 else 0.0),
            "limiting_reactant": result.limiting_reactant_r2,
        },
        {
            "reactant": "silica", "reaction": "R3", "fed_kmol_h": result.silica_fed_kmol_h,
            "reacted_kmol_h": result.silica_reacted_kmol_h,
            "residual_kmol_h": result.silica_unreacted_kmol_h,
            "fed_kg_h": result.silica_fed_kmol_h * registry.mw("silica"),
            "residual_kg_h": result.silica_unreacted_kmol_h * registry.mw("silica"),
            "conversion_fraction": (result.silica_reacted_kmol_h / result.silica_fed_kmol_h
                                    if result.silica_fed_kmol_h > 0 else 0.0),
            "limiting_reactant": (
                "Gas-destined fluorine (SiF4 target) and reactive silica availability"
            ),
        },
        {
            "reactant": "h2so4", "reaction": "R1/R2/R4", "fed_kmol_h": result.acid_fed_kmol_h,
            "reacted_kmol_h": result.acid_net_stoichiometric_kmol_h,
            "residual_kmol_h": result.acid_excess_kmol_h,
            "fed_kg_h": result.acid_fed_pure_kg_h,
            "residual_kg_h": result.acid_excess_kg_h,
            "conversion_fraction": (result.acid_net_stoichiometric_kmol_h / result.acid_fed_kmol_h
                                    if result.acid_fed_kmol_h > 0 else 0.0),
            "limiting_reactant": result.limiting_reactant_r1,
        },
    ]
    return pd.DataFrame(rows)


def reactor_product_table(result: ReactionResult, registry: ComponentRegistry) -> pd.DataFrame:
    """Key reaction products and residuals (kmol/h, kg/h, t/d)."""
    items = [
        ("gypsum", "Dry gypsum formed (net of CaF2 diversion)", result.gypsum_formed_kmol_h),
        ("caf2", "CaF2 formed from cake-destined fluorine", result.caf2_formed_kmol_h),
        ("h3po4", "H3PO4 delivered to liquid (net of co-crystallization)", result.h3po4_net_to_liquid_kmol_h),
        ("p2o5_cocryst", "Co-crystallized P2O5 equivalent", result.p2o5_cocryst_formed_kmol_h),
        ("co2", "CO2 released from calcite", result.co2_formed_kmol_h),
        ("sif4", "SiF4 formed", result.sif4_formed_kmol_h),
        ("hf_gas", "HF gas slip", result.hf_gas_kmol_h),
        ("hf", "HF remaining in acid liquor", result.hf_liquid_kmol_h),
    ]
    rows = []
    for key, label, n in items:
        mw = registry.mw(key)
        rows.append({
            "component": key, "description": label, "kmol_h": n, "kg_h": n * mw,
            "t_d": n * mw * 24.0 / 1000.0,
        })
    return pd.DataFrame(rows)


def reactor_summary(result: ReactionResult) -> Dict[str, object]:
    """Compact dictionary of reactor headline values (for GUI/report)."""
    return {
        "extents_kmol_h": dict(result.extents_kmol_h),
        "acid_scale_factor": result.acid_scale_factor,
        "acid_limiting": result.acid_limiting,
        "limiting_reactant_r1": result.limiting_reactant_r1,
        "limiting_reactant_r2": result.limiting_reactant_r2,
        "actual_sulfate_excess_fraction": result.actual_sulfate_excess_fraction,
        "total_reaction_heat_mw": result.total_reaction_heat_kw / 1000.0,
        "apatite_conversion_of_fed": (result.apatite_reacted_kmol_h / result.apatite_fed_kmol_h
                                      if result.apatite_fed_kmol_h > 0 else 0.0),
        "note": "Extents are set by conversion inputs, not kinetics; residence time is not used to predict conversion.",
    }
