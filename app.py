"""Streamlit GUI for the wet-process phosphoric acid dihydrate simulator.

Run from the project directory:

    streamlit run app.py

Every table and figure is produced by solving the flowsheet with the values in
the form; nothing is hard-coded to the reference case.  The CLI in
``wet_process_simulator.main`` works without Streamlit.
"""

from __future__ import annotations

import json
import uuid
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import streamlit as st

from wet_process_simulator.components import (
    ATOMIC_WEIGHTS, GAS_KEYS, LIQUID_KEYS, CustomComponentSpec, build_registry,
)
from wet_process_simulator.flowsheet import SimulationResult, solve_flowsheet
from wet_process_simulator.inputs import (
    ACID, FEED_KINDS, ROCK, WASH, EnergyConfig, Feed, FeedComponent, FilterConfig,
    OperatingConditions, Scenario, reference_scenario, validate_scenario,
)
from wet_process_simulator.performance import headline_kpis, kpi_table
from wet_process_simulator.reporting import generate_outputs
from wet_process_simulator.validation import compare_to_reference, internal_consistency_checks

st.set_page_config(page_title="WPPA Dihydrate Simulator", page_icon="⚗️", layout="wide")

BUILTIN_SPECIAL = set(LIQUID_KEYS) | set(GAS_KEYS) | {
    "fluorapatite", "calcite", "silica", "gypsum", "caf2", "p2o5_cocryst",
}
OUTDIR = Path("outputs/gui_run")

CUSTOM_COLUMNS = ["key", "name", "formula", "mw", "phase", "role"]


def _init_state() -> None:
    if "initialized" in st.session_state:
        return
    ref = reference_scenario()
    st.session_state["scenario_name"] = ref.name
    st.session_state["scenario_description"] = ref.description
    st.session_state["feeds"] = []
    for f in ref.feeds:
        d = f.to_dict()
        d["id"] = uuid.uuid4().hex[:8]
        st.session_state["feeds"].append(d)
    st.session_state["conditions"] = ref.conditions.to_dict()
    st.session_state["energy"] = ref.energy.to_dict()
    st.session_state["filter"] = ref.filter.to_dict()
    st.session_state["customs"] = pd.DataFrame([
        {"key": "", "name": "", "formula": "", "mw": float("nan"), "phase": "solid", "role": "inert_solid"}
    ])
    st.session_state["impurity_distribution"] = dict(ref.impurity_distribution)
    st.session_state["result"] = None
    st.session_state["files"] = None
    st.session_state["run_error"] = None
    st.session_state["initialized"] = True


def _reset_to_reference() -> None:
    st.session_state.clear()
    _init_state()


def _custom_specs_from_df(df: pd.DataFrame) -> tuple[List[CustomComponentSpec], List[str]]:
    specs: List[CustomComponentSpec] = []
    errors: List[str] = []
    for idx, row in df.iterrows():
        def _txt(col: str) -> str:
            v = row.get(col)
            if v is None:
                return ""
            try:
                if pd.isna(v):
                    return ""
            except (TypeError, ValueError):
                pass
            return str(v).strip()
        key = _txt("key").lower().replace(" ", "_")
        if not key:
            continue
        name = _txt("name") or key
        formula = _txt("formula") or None
        mw_raw = row.get("mw")
        try:
            mw = None if mw_raw is None or pd.isna(mw_raw) or str(mw_raw).strip() == "" else float(mw_raw)
        except (TypeError, ValueError):
            mw = None
        phase = _txt("phase") or "solid"
        role = _txt("role") or "inert_solid"
        try:
            specs.append(CustomComponentSpec(
                key=key, name=name, formula=formula, mw=mw, phase=phase, role=role, description="User-defined component (non-reactive).",
            ))
        except Exception as exc:  # noqa: BLE001
            errors.append(f"Row {idx + 2}: {exc}")
    return specs, errors


def _clean_table(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out = out.dropna(how="all")
    return out.reset_index(drop=True)


def main() -> None:
    _init_state()
    st.title("Wet-Process Phosphoric Acid - Dihydrate Route Simulator")
    st.caption(
        "Converted stoichiometric reactor, flash energy balance, Ruth filtration, true N-stage countercurrent washing "
        "with internal wash-filtrate recycle, P2O5 loss accounting and reference validation. "
        "All results are calculated from the inputs below."
    )

    with st.sidebar:
        st.header("Run controls")
        if st.button("Load MaximaLabs reference scenario", width="stretch"):
            _reset_to_reference()
            st.rerun()
        st.write("")
        run_clicked = st.button("▶ Solve flowsheet", type="primary", width="stretch")
        st.write("")
        st.caption("CLI: `python -m wet_process_simulator.main run-reference --outdir outputs/reference`")
        st.caption("The reference case is an illustrative external benchmark, not plant data.")

    tab_inputs, tab_cond, tab_results = st.tabs(["1. Feeds & components", "2. Conditions & equipment", "3. Results"])

    # ------------------------------------------------------------------
    # Custom components editor first (so feeds can reference them)
    # ------------------------------------------------------------------
    with tab_inputs:
        st.subheader("Custom components")
        st.caption("Add arbitrary non-reactive components with a name, formula and/or molar mass. "
                   "Custom components are never assumed reactive; roles are limited to inert solid, impurity, dissolved or gas. "
                   "If a formula is given, MW is validated against it (and used for elemental balances).")
        customs_edited = st.data_editor(
            st.session_state["customs"],
            num_rows="dynamic",
            width="stretch",
            hide_index=True,
            key="customs_editor",
            column_config={
                "key": st.column_config.TextColumn("Key (unique id)", help="Lower-case identifier used in feeds"),
                "name": st.column_config.TextColumn("Display name"),
                "formula": st.column_config.TextColumn("Formula (optional)", help="e.g. MgSO4, Fe2O3; parsed for elements and MW"),
                "mw": st.column_config.NumberColumn("MW kg/kmol (optional)", min_value=0.0),
                "phase": st.column_config.SelectboxColumn("Phase", options=["solid", "liquid", "gas"]),
                "role": st.column_config.SelectboxColumn("Role", options=["inert_solid", "impurity", "dissolved", "gas"]),
            },
        )
        st.session_state["customs"] = customs_edited

    custom_specs, custom_errors = _custom_specs_from_df(customs_edited)
    registry_error = None
    try:
        registry = build_registry(custom_specs)
    except Exception as exc:  # noqa: BLE001
        registry = build_registry([])
        registry_error = str(exc)
        custom_specs = []
    if custom_errors or registry_error:
        st.error("Custom component definitions are not valid yet: " + " ".join(custom_errors + ([registry_error] if registry_error else [])))
    reg_options = list(registry.keys())

    # ------------------------------------------------------------------
    # Feeds editor
    # ------------------------------------------------------------------
    with tab_inputs:
        st.subheader("Process feeds")
        st.caption("Dynamic feed entry: name, total kg/h, wt% composition (must sum to 100%), temperature, pressure, phase and heat capacity. "
                   "At least one rock, one sulfuric_acid and one wash_water feed are required.")
        feeds: List[dict] = st.session_state["feeds"]
        c_add1, c_add2, c_add3 = st.columns([2, 2, 1])
        with c_add1:
            new_kind = st.selectbox("New feed kind", FEED_KINDS, key="new_feed_kind")
        with c_add2:
            new_name = st.text_input("New feed name", value=f"Additional {new_kind}", key="new_feed_name")
        with c_add3:
            st.write("")
            st.write("")
            if st.button("Add feed", width="stretch"):
                default_comp = {"rock": "fluorapatite", "sulfuric_acid": "h2so4", "wash_water": "water"}[new_kind]
                if default_comp not in registry:
                    default_comp = reg_options[0]
                feeds.append({
                    "id": uuid.uuid4().hex[:8], "name": new_name or f"Additional {new_kind}", "kind": new_kind,
                    "total_kg_per_h": 1000.0, "temperature_c": 25.0, "pressure_bar": 1.01325,
                    "phase": "solid" if new_kind == ROCK else "liquid", "cp_kj_kg_k": 1.0,
                    "components": [{"component": default_comp, "wt_percent": 100.0, "liquid_fraction": None}],
                    "enabled": True, "note": "User-added feed.",
                })
                st.rerun()
        for i, feed in enumerate(list(feeds)):
            is_enabled = feed.get("enabled", True)
            with st.expander(f"{'[enabled] ' if is_enabled else '[disabled] '}{feed.get('name', 'feed')} — {feed.get('kind', '')}", expanded=True):
                c1, c2, c3, c4 = st.columns([3, 2, 2, 1])
                with c1:
                    feed["name"] = st.text_input("Feed name", value=feed.get("name", "feed"),
                                                 key=f"feed_{feed['id']}_name", label_visibility="collapsed")
                with c2:
                    feed["kind"] = st.selectbox("Kind", FEED_KINDS, index=FEED_KINDS.index(feed["kind"]) if feed["kind"] in FEED_KINDS else 0,
                                                key=f"feed_{feed['id']}_kind", label_visibility="collapsed")
                with c3:
                    st.caption("kind (name above)")
                with c4:
                    feed["enabled"] = st.checkbox("Enabled", value=is_enabled, key=f"feed_{feed['id']}_enabled")
                n1, n2, n3, n4, n5 = st.columns(5)
                with n1:
                    feed["total_kg_per_h"] = st.number_input("Total flow (kg/h)", min_value=0.0, value=float(feed.get("total_kg_per_h", 0.0)),
                                                             step=100.0, format="%.2f", key=f"feed_{feed['id']}_flow")
                with n2:
                    feed["temperature_c"] = st.number_input("Temperature (C)", value=float(feed.get("temperature_c", 25.0)),
                                                            step=1.0, format="%.2f", key=f"feed_{feed['id']}_temp")
                with n3:
                    feed["pressure_bar"] = st.number_input("Pressure (bar)", min_value=0.001, value=float(feed.get("pressure_bar", 1.01325)),
                                                           step=0.01, format="%.4f", key=f"feed_{feed['id']}_pres")
                with n4:
                    phases = ["solid", "liquid", "gas"]
                    feed["phase"] = st.selectbox("Phase", phases, index=phases.index(feed.get("phase", "solid")) if feed.get("phase") in phases else 0,
                                                 key=f"feed_{feed['id']}_phase")
                with n5:
                    feed["cp_kj_kg_k"] = st.number_input("cp (kJ/kg/K)", min_value=0.01, value=float(feed.get("cp_kj_kg_k", 1.0)),
                                                         step=0.05, format="%.3f", key=f"feed_{feed['id']}_cp")

                comp_df = pd.DataFrame(feed.get("components", []))
                if "component" not in comp_df:
                    comp_df = pd.DataFrame(columns=["component", "wt_percent", "liquid_fraction"])
                for col in ("component", "wt_percent", "liquid_fraction"):
                    if col not in comp_df:
                        comp_df[col] = None
                comp_df = comp_df[["component", "wt_percent", "liquid_fraction"]]
                edited = st.data_editor(
                    comp_df, num_rows="dynamic", width="stretch", hide_index=True,
                    key=f"feed_{feed['id']}_comp_{len(reg_options)}",
                    column_config={
                        "component": st.column_config.SelectboxColumn("Component", options=reg_options, required=True),
                        "wt_percent": st.column_config.NumberColumn("wt%", min_value=0.0, max_value=100.0, format="%.4f"),
                        "liquid_fraction": st.column_config.NumberColumn(
                            "Liquid split to acid (0-1, optional)", min_value=0.0, max_value=1.0, format="%.3f",
                            help="For non-built-in species: fraction reporting to the acid liquid; remainder to cake. "
                                 "Blank = scenario default (solids to cake, dissolved/liquid to liquid)."),
                    },
                )
                edited = _clean_table(edited)
                feed["components"] = [
                    {"component": str(r["component"]).strip().lower() if r.get("component") is not None else "",
                     "wt_percent": float(r["wt_percent"]) if pd.notna(r.get("wt_percent")) else 0.0,
                     "liquid_fraction": None if pd.isna(r.get("liquid_fraction")) else float(r["liquid_fraction"])}
                    for _, r in edited.iterrows()
                ]
                wt_sum = sum(c["wt_percent"] for c in feed["components"])
                st.caption(f"Composition sum: **{wt_sum:.4f} wt%** ({len(feed['components'])} component(s)). "
                           + ("OK." if abs(wt_sum - 100.0) <= 0.01 else "Adjust to sum to 100.00 wt%."))
                if st.button("Remove this feed", key=f"remove_{feed['id']}"):
                    feeds.pop(i)
                    st.rerun()
        st.session_state["feeds"] = feeds

        # Impurity / liquid splits
        st.subheader("Impurity and dissolved-species splits (optional)")
        st.caption("User-specified fraction of each non-built-in component sent to the product acid; the remainder reports to the cake. "
                   "No universal distribution coefficients or impurity acid consumption are assumed. "
                   "Values here override per-feed liquid_fraction.")
        imp = dict(st.session_state.get("impurity_distribution", {}))
        impurity_keys = [k for k in registry.keys() if k not in BUILTIN_SPECIAL]
        if impurity_keys:
            cols = st.columns(min(3, len(impurity_keys)))
            for j, k in enumerate(impurity_keys):
                comp = registry[k]
                default = float(imp.get(k, 1.0 if comp.role == "dissolved" or comp.phase == "liquid" else 0.0))
                with cols[j % len(cols)]:
                    val = st.number_input(f"{comp.name} ({k}) -> product acid (-)", min_value=0.0, max_value=1.0,
                                          value=min(max(default, 0.0), 1.0), step=0.05, key=f"imp_{k}")
                    imp[k] = float(val)
            st.session_state["impurity_distribution"] = imp
        else:
            st.info("Add an impurity solid or custom component above to activate impurity splits.")

    # ------------------------------------------------------------------
    # Conditions
    # ------------------------------------------------------------------
    cond = dict(st.session_state["conditions"])
    energy = dict(st.session_state["energy"])
    filt = dict(st.session_state["filter"])
    with tab_cond:
        st.subheader("Reaction, reactor and flash conditions")
        a, b, c = st.columns(3)
        with a:
            cond["reactor_temperature_c"] = st.number_input("Reactor temperature (C)", value=float(cond["reactor_temperature_c"]), step=1.0)
            cond["flash_temperature_mode"] = st.selectbox("Flash temperature mode", ["temperature", "pressure"],
                                                           index=["temperature", "pressure"].index(cond["flash_temperature_mode"]),
                                                           help="'temperature': T_flash is specified and pressure is checked for consistency. "
                                                                "'pressure': T_flash is the water saturation temperature at the specified pressure.")
            cond["flash_temperature_c"] = st.number_input("Flash outlet temperature (C) [temperature mode]", value=float(cond["flash_temperature_c"]), step=1.0)
            cond["flash_pressure_bar"] = st.number_input("Flash pressure (bar)", min_value=0.001, value=float(cond["flash_pressure_bar"]), step=0.005, format="%.4f")
            cond["attack_efficiency"] = st.number_input("Fluorapatite attack efficiency X (-)", min_value=0.001, max_value=1.0, value=float(cond["attack_efficiency"]), step=0.005, format="%.4f")
            cond["calcite_conversion"] = st.number_input("Calcite conversion (-)", min_value=0.0, max_value=1.0, value=float(cond["calcite_conversion"]), step=0.01, format="%.4f")
        with b:
            cond["cocrystallized_p2o5_fraction_of_attacked"] = st.number_input("Co-crystallized P2O5 / attacked P2O5 (-)", min_value=0.0, max_value=0.99,
                                                                                value=float(cond["cocrystallized_p2o5_fraction_of_attacked"]), step=0.005, format="%.4f")
            cond["fluorine_to_gas"] = st.number_input("Fluorine to gas (fraction of released F)", min_value=0.0, max_value=1.0, value=float(cond["fluorine_to_gas"]), step=0.01, format="%.4f")
            cond["fluorine_to_cake"] = st.number_input("Fluorine to cake as CaF2 (fraction)", min_value=0.0, max_value=1.0, value=float(cond["fluorine_to_cake"]), step=0.01, format="%.4f")
            f_acid = 1.0 - cond["fluorine_to_gas"] - cond["fluorine_to_cake"]
            st.caption(f"Fluorine remaining in acid liquor: **{f_acid:.4f}** (must be >= 0).")
            cond["sif4_fraction_of_gas_fluorine"] = st.number_input("SiF4 fraction of gas-destined F (-)", min_value=0.0, max_value=1.0, value=float(cond["sif4_fraction_of_gas_fluorine"]), step=0.05, format="%.4f")
            cond["residence_time_h"] = st.number_input("Residence time for holdup (h)", min_value=0.01, value=float(cond["residence_time_h"]), step=0.5)
        with c:
            cond["acid_flow_mode"] = st.selectbox("Acid sizing mode", ["target_sulfate_excess", "fixed_feed"], index=["target_sulfate_excess", "fixed_feed"].index(cond["acid_flow_mode"]),
                                                  help="target_sulfate_excess: rescale acid feed to meet target excess. fixed_feed: use entered acid flow; H2SO4 may limit conversion.")
            cond["sulfate_excess_fraction"] = st.number_input("Target sulfate excess (-)", value=float(cond["sulfate_excess_fraction"]), step=0.005, format="%.4f")
            cond["slurry_solids_target_wt_fraction"] = st.number_input("Slurry solids target (-)", min_value=0.01, max_value=0.99, value=float(cond["slurry_solids_target_wt_fraction"]), step=0.01, format="%.4f")
            cond["slurry_density_kg_m3"] = st.number_input("Slurry density for holdup volume (kg/m3, 0 = not computed)", min_value=0.0,
                                                            value=float(cond["slurry_density_kg_m3"] or 0.0), step=50.0)
            if cond["slurry_density_kg_m3"] == 0.0:
                cond["slurry_density_kg_m3"] = None

        st.subheader("Filtration cake retention and countercurrent washing")
        d, e, f = st.columns(3)
        with d:
            cond["cake_liquor_ratio_kg_per_kg"] = st.number_input("Cake liquor ratio L/dry solids (kg/kg)", min_value=0.0, value=float(cond["cake_liquor_ratio_kg_per_kg"]), step=0.01, format="%.4f",
                                                                   help="Empirical retention L = r x dry solids; independent of Ruth filter sizing.")
            cond["wash_stages"] = st.number_input("Countercurrent wash stages N (-)", min_value=1, max_value=30, value=int(cond["wash_stages"]), step=1)
            cond["wash_stage_efficiency"] = st.number_input("Wash stage efficiency input (-)", min_value=0.05, max_value=1.0, value=float(cond["wash_stage_efficiency"]), step=0.05, format="%.4f",
                                                             help="1.0 = exact ideal stages; values < 1 use the documented shortcut N_eff = eta x N.")
        with e:
            cond["wash_mode"] = st.selectbox("Wash mode", ["target_soluble_loss", "fixed_wash_flow"], index=["target_soluble_loss", "fixed_wash_flow"].index(cond["wash_mode"]),
                                             help="target_soluble_loss solves wash water for the target loss; fixed_wash_flow uses the entered wash-water feed flow and reports the resulting loss.")
            cond["target_soluble_p2o5_loss_fraction"] = st.number_input("Target water-soluble P2O5 loss (fraction of feed)", min_value=0.0001, max_value=0.99,
                                                                          value=float(cond["target_soluble_p2o5_loss_fraction"]), step=0.001, format="%.4f",
                                                                          disabled=cond["wash_mode"] != "target_soluble_loss")
        with f:
            st.caption("Wash water flow is solved in `target_soluble_loss` mode; in `fixed_wash_flow` mode it is the summed wash_water feed flow from Tab 1.")

        st.subheader("Flash energy balance inputs")
        g, h, i = st.columns(3)
        with g:
            energy["h3po4_solution_heat_kj_per_kg"] = st.number_input("H3PO4 solution heat (kJ/kg H3PO4)", value=float(energy["h3po4_solution_heat_kj_per_kg"]), step=1.0)
            energy["h2so4_dilution_heat_kj_per_kg"] = st.number_input("H2SO4 dilution heat (kJ/kg pure H2SO4)", value=float(energy["h2so4_dilution_heat_kj_per_kg"]), step=1.0)
        with h:
            energy["heat_loss_kw"] = st.number_input("Heat loss (kW, positive = lost)", min_value=0.0, value=float(energy["heat_loss_kw"]), step=100.0)
            energy["extra_heat_kw"] = st.number_input("Extra heat input (kW)", value=float(energy["extra_heat_kw"]), step=100.0)
        with i:
            energy["slurry_cp_kj_kg_k"] = st.number_input("Slurry cp for reactor->flash cooling (kJ/kg/K)", min_value=0.1, value=float(energy["slurry_cp_kj_kg_k"]), step=0.1)
            latent_override = st.number_input("Latent heat override (kJ/kg, 0 = use correlation)", min_value=0.0,
                                              value=float(energy["latent_heat_override_kj_per_kg"] or 0.0), step=10.0)
            energy["latent_heat_override_kj_per_kg"] = None if latent_override == 0.0 else float(latent_override)

        st.subheader("Ruth constant-pressure filter sizing")
        filt["enabled"] = st.checkbox("Enable Ruth filter sizing", value=bool(filt["enabled"]))
        j1, j2, j3, j4 = st.columns(4)
        with j1:
            filt["specific_resistance_m_per_kg"] = st.number_input("Specific cake resistance alpha (m/kg)", min_value=1.0, value=float(filt["specific_resistance_m_per_kg"]), format="%.3e", step=1.0e7)
            filt["medium_resistance_per_m"] = st.number_input("Medium resistance Rm (1/m)", min_value=0.0, value=float(filt["medium_resistance_per_m"]), format="%.3e", step=1.0e8)
        with j2:
            filt["pressure_drop_pa"] = st.number_input("Pressure drop (Pa)", min_value=1.0, value=float(filt["pressure_drop_pa"]), step=1000.0)
            filt["cycle_s"] = st.number_input("Cycle time (s)", min_value=1.0, value=float(filt["cycle_s"]), step=10.0)
        with j3:
            filt["form_fraction"] = st.number_input("Formation fraction (-)", min_value=0.01, max_value=0.99, value=float(filt["form_fraction"]), step=0.01)
            filt["wash_fraction"] = st.number_input("Wash fraction (-)", min_value=0.0, max_value=0.99, value=float(filt["wash_fraction"]), step=0.01)
        with j4:
            filt["dry_fraction"] = st.number_input("Dry fraction (-)", min_value=0.0, max_value=0.99, value=float(filt["dry_fraction"]), step=0.01)
            filt["filtrate_density_kg_m3"] = st.number_input("Filtrate density (kg/m3) [assumed]", min_value=100.0, value=float(filt["filtrate_density_kg_m3"]), step=10.0)
            filt["filtrate_viscosity_pa_s"] = st.number_input("Filtrate viscosity (Pa.s)", min_value=1.0e-5, value=float(filt["filtrate_viscosity_pa_s"]), format="%.3e", step=1.0e-4)
        if abs(filt["form_fraction"] + filt["wash_fraction"] + filt["dry_fraction"] - 1.0) > 1e-6:
            st.warning("Filter sector fractions must sum to 1.0 before solving.")

    st.session_state["conditions"] = cond
    st.session_state["energy"] = energy
    st.session_state["filter"] = filt

    # ------------------------------------------------------------------
    # Build scenario from state (used when Run is clicked)
    # ------------------------------------------------------------------
    def build_scenario() -> Scenario:
        feed_objs: List[Feed] = []
        for f in st.session_state["feeds"]:
            comps = []
            for c in f.get("components", []):
                key = str(c.get("component") or "").strip().lower()
                if not key:
                    continue
                comps.append(FeedComponent(component=key, wt_percent=float(c.get("wt_percent", 0.0)), liquid_fraction=c.get("liquid_fraction")))
            feed_objs.append(Feed(
                name=str(f.get("name", "feed")), kind=str(f.get("kind", ROCK)), total_kg_per_h=float(f.get("total_kg_per_h", 0.0)),
                temperature_c=float(f.get("temperature_c", 25.0)), pressure_bar=float(f.get("pressure_bar", 1.01325)),
                phase=str(f.get("phase", "solid")), cp_kj_kg_k=float(f.get("cp_kj_kg_k", 1.0)), components=comps,
                enabled=bool(f.get("enabled", True)), note=str(f.get("note", "")),
            ))
        return Scenario(
            name=str(st.session_state["scenario_name"]),
            description=str(st.session_state["scenario_description"]),
            feeds=feed_objs,
            conditions=OperatingConditions.from_dict(st.session_state["conditions"]),
            energy=EnergyConfig.from_dict(st.session_state["energy"]),
            filter=FilterConfig.from_dict(st.session_state["filter"]),
            impurity_distribution={k: float(v) for k, v in st.session_state["impurity_distribution"].items() if k not in BUILTIN_SPECIAL},
            custom_components=custom_specs,
        )

    if run_clicked:
        st.session_state["result"] = None
        st.session_state["files"] = None
        st.session_state["run_error"] = None
        try:
            scenario = build_scenario()
            warnings, errors = validate_scenario(scenario)
            if errors:
                raise ValueError("Input validation failed:\n- " + "\n- ".join(errors))
            res = solve_flowsheet(scenario)
            files = generate_outputs(res, OUTDIR, make_plots=True, make_sensitivity=False)
            st.session_state["result"] = res
            st.session_state["files"] = files
            st.session_state["validation_warnings"] = warnings
        except Exception as exc:  # noqa: BLE001
            st.session_state["run_error"] = f"{type(exc).__name__}: {exc}"

    # ------------------------------------------------------------------
    # Results
    # ------------------------------------------------------------------
    with tab_results:
        res: Optional[SimulationResult] = st.session_state.get("result")
        if st.session_state.get("run_error"):
            st.error("Solve failed: " + st.session_state["run_error"])
        if res is None:
            st.info("Set feeds and conditions in Tabs 1 and 2, then press **Solve flowsheet** in the sidebar.")
        else:
            st.success(f"Solved: {res.scenario.name}")
            for w in st.session_state.get("validation_warnings", []):
                st.warning(w)
            for d in res.diagnostics:
                if d["level"] == "error":
                    st.error(f"{d['source']}: {d['message']}")
                elif d["level"] == "warning":
                    st.warning(f"{d['source']}: {d['message']}")

            metrics = headline_kpis(res.performance)
            cols = st.columns(5)
            for k, (label, value, unit) in enumerate(metrics):
                cols[k % 5].metric(label, f"{value:,.2f} {unit}" if abs(value) < 1e6 else f"{value:,.4g} {unit}")

            files = st.session_state.get("files") or {}
            dl1, dl2, dl3, dl4 = st.columns(4)
            if files.get("report_md") and Path(files["report_md"]).exists():
                dl1.download_button("Download engineering report (.md)", Path(files["report_md"]).read_bytes(), file_name="engineering_report.md", width="stretch")
            if files.get("workbook") and Path(files["workbook"]).exists():
                dl2.download_button("Download Excel workbook", Path(files["workbook"]).read_bytes(), file_name="workbook.xlsx", width="stretch")
            if files.get("kpis.csv") and Path(files["kpis.csv"]).exists():
                dl3.download_button("Download KPIs CSV", Path(files["kpis.csv"]).read_bytes(), file_name="kpis.csv", width="stretch")
            if files.get("scenario_json") and Path(files["scenario_json"]).exists():
                dl4.download_button("Download scenario JSON", Path(files["scenario_json"]).read_bytes(), file_name="scenario.json", width="stretch")

            tabs = st.tabs(["PFD & streams", "KPIs & validation", "Reactions", "Balances", "Energy / filter / wash", "Losses & distributions", "Diagnostics"])
            with tabs[0]:
                pfd = OUTDIR / "figures" / "pfd.png"
                if pfd.exists():
                    st.image(str(pfd), width="stretch")
                from wet_process_simulator.reporting import streams_table
                st.dataframe(streams_table(res), width="stretch", hide_index=True)
            with tabs[1]:
                st.subheader("Reference comparison")
                st.caption("Comparison bands are explicit in performance.KPI_SPECS. DEVIATION rows are shown, not hidden.")
                st.dataframe(compare_to_reference(res), width="stretch", hide_index=True)
                st.subheader("Internal consistency checks")
                st.dataframe(internal_consistency_checks(res), width="stretch", hide_index=True)
            with tabs[2]:
                from wet_process_simulator.reactor import reaction_table, reactant_conversion_table, reactor_product_table
                st.dataframe(reaction_table(res.reaction, res.registry), width="stretch", hide_index=True)
                st.dataframe(reactant_conversion_table(res.reaction, res.registry), width="stretch", hide_index=True)
                st.dataframe(reactor_product_table(res.reaction, res.registry), width="stretch", hide_index=True)
            with tabs[3]:
                st.dataframe(res.unit_balances, width="stretch", hide_index=True)
                st.dataframe(res.component_balance, width="stretch", hide_index=True)
                st.dataframe(res.element_balance, width="stretch", hide_index=True)
                st.json(res.elemental_coverage)
            with tabs[4]:
                from wet_process_simulator.reporting import energy_breakdown_table, filtration_table, wash_summary_table
                ft = filtration_table(res)
                ft["value"] = ft["value"].astype(str)
                wt = wash_summary_table(res)
                wt["value"] = wt["value"].astype(str)
                st.dataframe(energy_breakdown_table(res), width="stretch", hide_index=True)
                st.dataframe(ft, width="stretch", hide_index=True)
                st.dataframe(wt, width="stretch", hide_index=True)
            with tabs[5]:
                from wet_process_simulator.reporting import losses_table
                st.dataframe(losses_table(res), width="stretch", hide_index=True)
                st.json(res.distributions["fluorine"])
                imp = res.distributions["impurities"]
                st.dataframe(pd.DataFrame(imp) if imp else pd.DataFrame({"note": ["No impurity components with positive flow."]}), width="stretch", hide_index=True)
            with tabs[6]:
                st.dataframe(pd.DataFrame(res.diagnostics), width="stretch", hide_index=True)
                st.json(res.wash_calculation)
                st.json(res.convergence)


if __name__ == "__main__":
    main()
