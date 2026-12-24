"""Coupled attack/digestion, flash, filtration, washing and recycle solver."""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

from .components import (
    ATOMIC_WEIGHTS, GAS_KEYS, LIQUID_KEYS, ComponentRegistry, CustomComponentSpec, build_registry,
)
from .energy_balance import EnergyResult, compute_energy_balance
from .filtration import RuthFilterResult, solve_ruth_filtration
from .inputs import (
    ACID, ROCK, WASH, EnergyConfig, Feed, FeedComponent, OperatingConditions, Scenario, ValidationError,
    reference_scenario, validate_scenario,
)
from .losses import LossResult, compute_loss_summary
from .mass_balance import (
    component_balance_table, element_balance_table, elemental_coverage, overall_mass_balance,
    unit_mass_balances,
)
from .reactor import solve_reactor
from .reactions import ReactionResult
from .streams import Stream, add_streams, empty_stream, scale_stream, stream_from_mass_dict, subtract_streams
from .washing import WashStageResult, solve_countercurrent_wash


class InfeasibleState(RuntimeError):
    """Raised when a trial wash flow / evaporation cannot produce a physical state."""


@dataclass
class SimulationResult:
    scenario: Scenario
    registry: ComponentRegistry
    feeds_scaled: List[Stream]
    feed_streams: List[Stream]
    product_streams: List[Stream]
    streams: Dict[str, Stream]
    reaction: ReactionResult
    energy: EnergyResult
    washing: WashStageResult
    losses: LossResult
    ruth_filter: Optional[RuthFilterResult]
    reactor: Dict[str, float]
    filtration: Dict[str, float]
    performance: Dict[str, float]
    distributions: Dict[str, object]
    overall_balance: Dict[str, float]
    unit_balances: pd.DataFrame
    component_balance: pd.DataFrame
    element_balance: pd.DataFrame
    elemental_coverage: Dict[str, object]
    wash_calculation: Dict[str, object]
    diagnostics: List[dict]
    convergence: Dict[str, object]


def _liquid_fraction_map(scenario: Scenario, registry: ComponentRegistry) -> Dict[str, float]:
    """Resolve liquid/solid split for non-built-in liquid species and impurities."""
    result: Dict[str, float] = {}
    feed_overrides: Dict[str, List[float]] = {}
    for feed in scenario.feeds:
        if not feed.enabled:
            continue
        for fc in feed.components:
            if fc.liquid_fraction is not None:
                feed_overrides.setdefault(fc.component.lower(), []).append(float(fc.liquid_fraction))
    for key, comp in registry.items():
        if key in LIQUID_KEYS:
            result[key] = 1.0
        elif key in GAS_KEYS or comp.role == "gas":
            result[key] = 0.0
        elif key in scenario.impurity_distribution:
            result[key] = float(scenario.impurity_distribution[key])
        elif key in feed_overrides:
            vals = feed_overrides[key]
            if max(vals) - min(vals) > 1e-9:
                raise ValueError(
                    f"Component {key!r} has conflicting liquid_fraction values in different feeds; use the "
                    "scenario-level impurity_distribution to set one split."
                )
            result[key] = vals[0]
        elif comp.role == "dissolved":
            result[key] = 1.0
        elif comp.phase == "liquid":
            result[key] = 1.0
        else:
            result[key] = 0.0
    # Built-in liquid acid/gas keys cannot be overridden.
    for key in list(LIQUID_KEYS) + list(GAS_KEYS):
        result[key] = 1.0 if key in LIQUID_KEYS else 0.0
    return result


def _scaled_feed_streams(
    feeds: Sequence[Feed], registry: ComponentRegistry, acid_scale: float, wash_scale: float,
) -> List[Stream]:
    out: List[Stream] = []
    for feed in feeds:
        if not feed.enabled:
            continue
        factor = acid_scale if feed.kind == ACID else (wash_scale if feed.kind == WASH else 1.0)
        wt_total = sum(fc.wt_percent for fc in feed.components)
        moles: Dict[str, float] = {k: 0.0 for k in registry.keys()}
        for fc in feed.components:
            mass = feed.total_kg_per_h * fc.wt_percent / wt_total * factor
            moles[fc.component.lower()] += mass / registry.mw(fc.component.lower())
        s = Stream(
            name=feed.name, description=feed.note or f"{feed.kind} feed",
            temperature_c=feed.temperature_c, pressure_bar=feed.pressure_bar, phase=feed.phase,
            category="feed", from_unit="Feed", to_unit="Attack & digestion" if feed.kind != WASH else "Wash circuit",
            moles_kmol_h=moles, registry=registry,
        )
        s.clean()
        out.append(s)
    return out


def _feed_moles(streams: Sequence[Stream], registry: ComponentRegistry) -> Dict[str, float]:
    totals = {k: 0.0 for k in registry.keys()}
    for s in streams:
        for k, n in s.moles_kmol_h.items():
            totals[k] = totals.get(k, 0.0) + n
    return totals


def _p2o5_equivalent_from_elements(moles: Mapping[str, float], registry: ComponentRegistry) -> Tuple[float, float]:
    """Return (kmol P atoms, kg P2O5 equivalent) from all P-bearing components."""
    p_atoms = 0.0
    for key, n in moles.items():
        p_atoms += n * registry[key].elements.get("P", 0.0)
    mw_p2o5 = registry.mw("p2o5_cocryst")
    mw_p = ATOMIC_WEIGHTS["P"]
    # 1 mol P2O5 contains 2 mol P.
    kg_p2o5 = p_atoms * 0.5 * mw_p2o5
    return p_atoms, kg_p2o5


@dataclass
class _BaseState:
    feeds_scaled: List[Stream]
    feed_streams: List[Stream]
    wash_streams: List[Stream]
    feed_moles: Dict[str, float]
    liquid_moles: Dict[str, float]          # before evaporation, no recycle
    solid_moles: Dict[str, float]
    gas_moles: Dict[str, float]
    dry_solids_mass_kg_h: float
    liquid_base_mass_kg_h: float
    wash_mass_kg_h: float
    wash_composition: Dict[str, float]
    liquid_keys: List[str]
    retained_liquor_kg_h: float
    feed_p2o5_kg_h: float
    feed_p_kmol_h: float
    liquid_fractions: Dict[str, float]


def _build_base_state(
    scenario: Scenario, registry: ComponentRegistry, reaction: ReactionResult,
    acid_scale: float, wash_scale: float, liquid_fractions: Mapping[str, float],
) -> _BaseState:
    feeds_scaled = _scaled_feed_streams(scenario.feeds, registry, acid_scale, wash_scale)
    # Wash water enters at the wash stage, not in the reactor: it must not be
    # counted in the reactor liquid inventory or it would be double-counted
    # against the recycle stream.
    feed_streams = [s for s in feeds_scaled if s.to_unit.startswith("Attack")]
    wash_streams = [s for s in feeds_scaled if s.to_unit.startswith("Wash")]
    feed_moles = _feed_moles(feed_streams, registry)
    net = reaction.net_generation_kmol_h
    liquid_moles = {k: 0.0 for k in registry.keys()}
    solid_moles = {k: 0.0 for k in registry.keys()}
    gas_moles = {k: 0.0 for k in registry.keys()}
    liquid_keys: List[str] = []
    for key in registry.keys():
        comp = registry[key]
        avail = feed_moles.get(key, 0.0) + net.get(key, 0.0)
        if key == "water":
            # Reaction water can be supplied by the internal wash-filtrate
            # recycle; a negative base amount is allowed here and checked once
            # the recycle flow is added (see _solve_recycle).
            pass
        elif avail < -1e-5:
            raise ValueError(
                f"Component {key!r} has negative available amount {avail:.6g} kmol/h after reactions. "
                "This indicates a reaction/feed inconsistency."
            )
        else:
            avail = max(0.0, avail)
        if key in GAS_KEYS or comp.role == "gas":
            gas_moles[key] = avail
            continue
        f_liq = 1.0 if key in LIQUID_KEYS else float(liquid_fractions.get(key, 0.0))
        if f_liq > 1e-12 and key not in liquid_keys:
            liquid_keys.append(key)
        liquid_moles[key] = avail * f_liq
        solid_moles[key] = avail * (1.0 - f_liq)
    # Keep the four built-in liquid keys in every stage solve for consistent recycle vectors.
    for key in LIQUID_KEYS:
        if key not in liquid_keys:
            liquid_keys.append(key)
    dry_mass = sum(v * registry.mw(k) for k, v in solid_moles.items())
    liq_mass = sum(v * registry.mw(k) for k, v in liquid_moles.items())
    wash_mass = sum(s.mass_kg_h() for s in wash_streams)
    if wash_mass <= 0:
        raise InfeasibleState("Wash feed mass is zero.")
    wash_comp_mass = {k: 0.0 for k in registry.keys()}
    for s in wash_streams:
        for k, m in s.mass_dict().items():
            wash_comp_mass[k] += m
    wash_comp = {k: wash_comp_mass[k] / wash_mass for k in registry.keys()}
    retained = scenario.conditions.cake_liquor_ratio_kg_per_kg * dry_mass
    p_kmol, p2o5_kg = _p2o5_equivalent_from_elements(feed_moles, registry)
    return _BaseState(
        feeds_scaled=feeds_scaled, feed_streams=feed_streams, wash_streams=wash_streams,
        feed_moles=feed_moles, liquid_moles=liquid_moles, solid_moles=solid_moles, gas_moles=gas_moles,
        dry_solids_mass_kg_h=dry_mass, liquid_base_mass_kg_h=liq_mass, wash_mass_kg_h=wash_mass,
        wash_composition=wash_comp, liquid_keys=liquid_keys, retained_liquor_kg_h=retained,
        feed_p2o5_kg_h=p2o5_kg, feed_p_kmol_h=p_kmol, liquid_fractions=dict(liquid_fractions),
    )


@dataclass
class _InnerState:
    base: _BaseState
    energy: EnergyResult
    wash: WashStageResult
    recycle_moles: Dict[str, float]
    recycle_guess: np.ndarray
    reactor_liquid_moles: Dict[str, float]
    reactor_liquid_mass_kg_h: float
    bulk_filtrate_moles: Dict[str, float]
    bulk_filtrate_mass_kg_h: float
    final_cake_liquor_moles: Dict[str, float]
    wash_recycle_moles: Dict[str, float]
    product_p2o5_kg_h: float
    final_soluble_p2o5_kg_h: float
    recycle_residual: float


def _solve_recycle(
    base: _BaseState,
    W: float,
    energy: EnergyResult,
    scenario: Scenario,
    registry: ComponentRegistry,
    R_guess: Optional[np.ndarray] = None,
) -> _InnerState:
    """Converge the internal wash-filtrate recycle for fixed wash flow and evaporation."""
    c = scenario.conditions
    mw_water = registry.mw("water")
    keys = base.liquid_keys
    mw = np.array([registry.mw(k) for k in keys], dtype=float)
    base_vec = np.array([base.liquid_moles.get(k, 0.0) for k in keys], dtype=float)
    evap_moles = energy.water_evaporated_kg_h / mw_water
    base_vec = base_vec.copy()
    base_vec[keys.index("water")] -= evap_moles
    # The water balance before recycle may be negative: reaction water is
    # supplied by the wash filtrate.  Non-negativity is enforced after adding
    # the recycle in wash_for().
    bad = {keys[i]: base_vec[i] for i in range(len(keys)) if base_vec[i] < -1e-6 and keys[i] != "water"}
    if bad:
        raise InfeasibleState(f"Negative liquid inventory before recycle for: {bad}.")
    L = base.retained_liquor_kg_h
    if L <= 0:
        # No retained liquor: no wash recycle is needed for solute; wash water still joins overall flow
        # through the cake-liquor/wash balance only if W=0. With L=0 the wash filtrate is not defined as a
        # cake-liquor displacement stream, so treat the wash water as leaving with the wash filtrate to product
        # is outside this architecture. Target mode rejects this case; fixed mode is flagged.
        raise InfeasibleState("cake_liquor_ratio is zero; the internal wash-recycle architecture needs retained liquor > 0.")
    y_wash = {k: float(base.wash_composition.get(k, 0.0)) for k in keys}
    eta = float(c.wash_stage_efficiency)
    n_stages = int(c.wash_stages)

    def wash_for(R: np.ndarray) -> Tuple[np.ndarray, WashStageResult]:
        if np.any(R < -1e-7):
            raise InfeasibleState("Negative recycle flow.")
        Rpos = np.maximum(R, 0.0)
        Nliq = base_vec + Rpos
        if np.any(Nliq < -1e-8):
            bad = {keys[i]: float(Nliq[i]) for i in range(len(keys)) if Nliq[i] < -1e-8}
            raise InfeasibleState(
                "Wash recycle cannot supply enough water/component inventory at this wash flow: "
                + ", ".join(f"{k}={v:.3g} kmol/h" for k, v in bad.items())
            )
        Nliq = np.maximum(Nliq, 0.0)
        Mliq = float(np.dot(Nliq, mw))
        if Mliq <= L * (1.0 + 1e-10):
            raise InfeasibleState(
                f"Reactor liquid ({Mliq:.1f} kg/h) is not larger than retained cake liquor ({L:.1f} kg/h)."
            )
        y0 = {keys[i]: float(Nliq[i] * mw[i] / Mliq) for i in range(len(keys))}
        wres = solve_countercurrent_wash(L, W, y0, y_wash, n_stages, eta, keys)
        y1 = wres.recycle_liquor_composition
        R_new = np.array([W * y1.get(k, 0.0) / registry.mw(k) for k in keys], dtype=float)
        return R_new, wres

    def residual(R: np.ndarray) -> np.ndarray:
        R_new, _ = wash_for(R)
        return (R_new - R) / (max(W, L, 1.0) / max(mw.mean(), 1.0))

    M_base = float(np.dot(base_vec, mw))
    if R_guess is None:
        # Start from a physically feasible recycle: enough water that the
        # reactor liquid inventory is positive and exceeds the retained cake
        # liquor (needed to define a bulk filtrate and a wash feed).
        need_mass = max(1.2 * L, 1.2 * L - M_base, 1.0)
        idx_w = keys.index("water")
        R = np.zeros(len(keys), dtype=float)
        R[idx_w] = max(0.0, need_mass / mw[idx_w], -base_vec[idx_w] + 0.1 * L / mw[idx_w])
    else:
        R = np.maximum(np.array(R_guess, dtype=float), 0.0)
        try:
            wash_for(R)
        except InfeasibleState:
            idx_w = keys.index("water")
            need_mass = max(1.2 * L, 1.2 * L - M_base, 1.0)
            R = np.zeros(len(keys), dtype=float)
            R[idx_w] = max(0.0, need_mass / mw[idx_w], -base_vec[idx_w] + 0.1 * L / mw[idx_w])
    converged = False
    last_err = float("inf")
    # Damped fixed-point iteration is cheap and usually converges in a few tens of iterations.
    damping = 0.6
    for _ in range(400):
        try:
            R_new, _ = wash_for(R)
        except InfeasibleState:
            break
        err = float(np.max(np.abs(residual(R))))
        last_err = err
        if err < 1e-11:
            converged = True
            break
        R_try = np.maximum(R + damping * (R_new - R), 0.0)
        try:
            wash_for(R_try)
            R = R_try
        except InfeasibleState:
            damping *= 0.5
            if damping < 1e-4:
                break
    if not converged:
        try:
            # Ensure the least-squares starting point itself is feasible.
            wash_for(R)
            sol = least_squares(
                residual, R, bounds=(0.0, np.inf), xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=600,
            )
            R = np.maximum(sol.x, 0.0)
            last_err = float(np.max(np.abs(residual(R))))
            converged = last_err < 1e-8
        except InfeasibleState:
            raise
    if not converged:
        raise InfeasibleState(f"Recycle iteration did not converge (scaled residual {last_err:.3e}).")
    if not converged:
        raise InfeasibleState(f"Recycle iteration did not converge (scaled residual {last_err:.3e}).")
    R_new, wres = wash_for(R)
    Nliq = np.maximum(base_vec + R, 0.0)
    Mliq = float(np.dot(Nliq, mw))
    if Mliq <= L * (1.0 + 1e-10):
        raise InfeasibleState(
            f"Reactor liquid ({Mliq:.1f} kg/h) is not larger than retained cake liquor ({L:.1f} kg/h)."
        )
    y0 = {keys[i]: float(Nliq[i] * mw[i] / Mliq) for i in range(len(keys))}
    # Re-solve wash at converged composition for consistent outputs.
    wres = solve_countercurrent_wash(L, W, y0, y_wash, n_stages, eta, keys)
    y1 = wres.recycle_liquor_composition
    yN = wres.final_cake_liquor_composition
    cake_liq_moles = {k: L * y0.get(k, 0.0) / registry.mw(k) for k in keys}
    final_liq_moles = {k: L * yN.get(k, 0.0) / registry.mw(k) for k in keys}
    recycle_moles = {k: W * y1.get(k, 0.0) / registry.mw(k) for k in keys}
    bulk_moles = {k: Nliq[i] - cake_liq_moles[k] for i, k in enumerate(keys)}
    if any(v < -1e-6 for v in bulk_moles.values()):
        raise InfeasibleState("Bulk filtrate has a negative component flow after cake-liquor retention.")
    bulk_moles = {k: max(0.0, v) for k, v in bulk_moles.items()}
    M_bulk = float(sum(bulk_moles[k] * registry.mw(k) for k in keys))
    mw_p2o5 = registry.mw("p2o5_cocryst")
    product_p2o5 = 0.5 * bulk_moles.get("h3po4", 0.0) * mw_p2o5
    final_soluble = 0.5 * final_liq_moles.get("h3po4", 0.0) * mw_p2o5
    return _InnerState(
        base=base, energy=energy, wash=wres,
        recycle_moles={k: float(R[i]) for i, k in enumerate(keys)},
        recycle_guess=R.copy(), reactor_liquid_moles={k: float(Nliq[i]) for i, k in enumerate(keys)},
        reactor_liquid_mass_kg_h=Mliq, bulk_filtrate_moles=bulk_moles, bulk_filtrate_mass_kg_h=M_bulk,
        final_cake_liquor_moles=final_liq_moles, wash_recycle_moles=recycle_moles,
        product_p2o5_kg_h=product_p2o5, final_soluble_p2o5_kg_h=final_soluble,
        recycle_residual=last_err,
    )


def _energy_for_state(
    scenario: Scenario, registry: ComponentRegistry, reaction: ReactionResult, base: _BaseState,
) -> EnergyResult:
    enabled = [f for f in scenario.feeds if f.enabled]
    terms = []
    for feed, stream in zip(enabled, base.feeds_scaled):
        terms.append({
            "feed": feed.name, "mass_kg_h": stream.mass_kg_h(), "cp_kj_kg_k": feed.cp_kj_kg_k,
            "inlet_temperature_c": feed.temperature_c,
        })
    h3po4_make_mass = reaction.h3po4_net_to_liquid_kmol_h * registry.mw("h3po4")
    base_slurry = base.dry_solids_mass_kg_h + base.liquid_base_mass_kg_h
    return compute_energy_balance(
        feed_terms=terms,
        q_reaction_kw=reaction.total_reaction_heat_kw,
        h3po4_solution_mass_kg_h=h3po4_make_mass,
        h2so4_fed_mass_kg_h=reaction.acid_fed_pure_kg_h,
        conditions=scenario.conditions,
        energy=scenario.energy,
        base_slurry_mass_kg_h=base_slurry,
        max_evaporation_kg_h=None,
    )


def solve_flowsheet(scenario: Scenario) -> SimulationResult:
    """Validate inputs, solve the coupled process and return all results."""
    warnings, errors = validate_scenario(scenario)
    if errors:
        raise ValidationError("Scenario validation failed:\n- " + "\n- ".join(errors))
    registry = build_registry(scenario.custom_components)
    c = scenario.conditions
    diagnostics: List[dict] = [{"level": "info", "source": "validation", "message": w} for w in warnings]

    # 1. Unscaled feed totals and acid target scaling.
    enabled_feeds = [f for f in scenario.feeds if f.enabled]
    base_all = {k: 0.0 for k in registry.keys()}
    acid_base = {k: 0.0 for k in registry.keys()}
    wash_base_mass = 0.0
    for feed in enabled_feeds:
        wt_total = sum(fc.wt_percent for fc in feed.components)
        for fc in feed.components:
            mass = feed.total_kg_per_h * fc.wt_percent / wt_total
            key = fc.component.lower()
            moles = mass / registry.mw(key)
            base_all[key] += moles
            if feed.kind == ACID:
                acid_base[key] += moles
        if feed.kind == WASH:
            wash_base_mass += feed.total_kg_per_h
    if wash_base_mass <= 0:
        raise ValidationError("Enabled wash-water feed has zero total flow.")
    reaction = solve_reactor(base_all, acid_base, c, registry)
    acid_scale = reaction.acid_scale_factor
    liquid_fractions = _liquid_fraction_map(scenario, registry)

    last_R: Optional[np.ndarray] = None
    eval_cache: Dict[float, Tuple[_InnerState, float]] = {}

    def evaluate_wash(W: float) -> Tuple[_InnerState, float]:
        nonlocal last_R
        if W <= 0:
            raise InfeasibleState("Wash flow must be > 0 in this architecture.")
        wash_scale = W / wash_base_mass
        try:
            base = _build_base_state(scenario, registry, reaction, acid_scale, wash_scale, liquid_fractions)
            energy = _energy_for_state(scenario, registry, reaction, base)
            inner = _solve_recycle(base, W, energy, scenario, registry, R_guess=last_R)
        except InfeasibleState:
            raise
        last_R = inner.recycle_guess
        return inner, wash_scale

    def cached_eval(W: float) -> Tuple[_InnerState, float, float]:
        key = round(float(W), 8)
        if key not in eval_cache:
            inner, ws = evaluate_wash(float(W))
            target = c.target_soluble_p2o5_loss_fraction * inner.base.feed_p2o5_kg_h
            cache_val = (inner, ws)
            eval_cache[key] = (inner, target)  # type: ignore[assignment]
            # residual stored separately to keep cache simple
            return inner, ws, inner.final_soluble_p2o5_kg_h - target
        inner, target = eval_cache[key]
        return inner, float(W) / wash_base_mass, inner.final_soluble_p2o5_kg_h - target

    wash_info: Dict[str, object] = {}
    if c.wash_mode == "fixed_wash_flow":
        W_sol = float(wash_base_mass)
        try:
            inner, wash_scale = evaluate_wash(W_sol)
        except InfeasibleState as exc:
            raise ValidationError(
                f"fixed_wash_flow scenario is infeasible at the entered wash-water flow "
                f"({W_sol * 24 / 1000.0:,.1f} t/d): {exc} Increase wash water, raise cake liquor ratio, "
                "or use wash_mode='target_soluble_loss'."
            ) from exc
        wash_info = {
            "mode": "fixed_wash_flow", "wash_flow_kg_h": W_sol, "wash_flow_t_d": W_sol * 24 / 1000.0,
            "solved": False, "outer_iterations": 0, "residual_kg_p2o5_h": 0.0,
            "note": "Wash flow is the summed enabled wash-water feed flow; soluble P2O5 loss is calculated.",
        }
    else:
        target_s = float(c.target_soluble_p2o5_loss_fraction)
        factors = [0.02, 0.05, 0.08, 0.12, 0.18, 0.25, 0.35, 0.5, 0.65, 0.8, 1.0,
                   1.25, 1.6, 2.0, 2.8, 4.0, 6.0, 9.0, 14.0, 22.0, 35.0, 60.0, 100.0]
        trials: List[Tuple[float, float]] = []
        W_lo: Optional[float] = None
        f_lo: Optional[float] = None
        W_hi: Optional[float] = None
        f_hi: Optional[float] = None
        first_feasible: Optional[Tuple[float, float]] = None
        last_infeasible_message = ""
        last_infeasible_W = 0.0
        grid = [wash_base_mass * fac for fac in factors]
        extra_factor = 160.0
        while True:
            found_bracket = False
            for W_try in grid:
                try:
                    _, _, res = cached_eval(W_try)
                except InfeasibleState as exc:
                    last_infeasible_message = str(exc)
                    last_infeasible_W = W_try
                    continue
                trials.append((W_try, res))
                if first_feasible is None:
                    first_feasible = (W_try, res)
                if res > 0:
                    W_lo, f_lo = W_try, res
                elif res < 0:
                    if W_lo is not None:
                        W_hi, f_hi = W_try, res
                        found_bracket = True
                        break
                    else:
                        # The first feasible grid point already loses LESS than the target.
                        # Loss rises as wash flow falls, so search downwards between the
                        # infeasible boundary (or zero) and this point for the crossing.
                        lo_W = last_infeasible_W if last_infeasible_W > 0 else 0.0
                        hi_W, hi_f = W_try, res
                        last_infeasible_message = ""
                        for _ in range(60):
                            mid_W = 0.5 * (lo_W + hi_W) if lo_W > 0 else 0.5 * hi_W
                            if hi_W - lo_W <= max(1e-6, 1e-10 * hi_W):
                                break
                            try:
                                _, _, mid_f = cached_eval(mid_W)
                            except InfeasibleState as exc:
                                lo_W = mid_W
                                last_infeasible_message = str(exc)
                                continue
                            if mid_f > 0.0:
                                W_lo, f_lo = mid_W, mid_f
                                W_hi, f_hi = hi_W, hi_f
                                found_bracket = True
                                break
                            if mid_f == 0.0:
                                W_lo = W_hi = mid_W
                                f_lo = f_hi = 0.0
                                found_bracket = True
                                break
                            hi_W, hi_f = mid_W, mid_f
                        if not found_bracket:
                            raise ValidationError(
                                "Target water-soluble P2O5 loss "
                                f"({target_s*100:.3f}% of feed) cannot be reached on the high-loss side of the "
                                "feasible wash-flow window: even at the lowest feasible wash flow the computed "
                                f"loss is below the target (last feasible W={hi_W:.1f} kg/h, residual={hi_f:.3f} kg/h). "
                                "Increase the target loss fraction, change the cake liquor ratio, or use "
                                "fixed_wash_flow. " + last_infeasible_message
                            )
                        break
                else:
                    W_hi, f_hi = W_try, res
                    W_lo, f_lo = W_try, res
                    found_bracket = True
                    break
            if found_bracket:
                break
            if not trials:
                raise ValidationError(
                    "No feasible wash flow found while bracketing the target soluble loss. Last infeasibility: "
                    + last_infeasible_message
                )
            if extra_factor > 1e6:
                raise ValidationError(
                    "Could not bracket the wash flow for the requested soluble P2O5 loss within a very large range. "
                    f"Last residual: {trials[-1][1]:.3f} kg/h."
                )
            extra_factor *= 1.7
            grid = [wash_base_mass * extra_factor]
        if W_lo is None or W_hi is None:
            raise ValidationError("Failed to construct a wash-flow bracket for the target soluble loss.")
        if abs(f_lo) < 1e-10:
            W_sol = W_lo
            inner, wash_scale, _ = cached_eval(W_sol)
        elif abs(f_hi) < 1e-10:
            W_sol = W_hi
            inner, wash_scale, _ = cached_eval(W_sol)
        else:
            def objective(W: float) -> float:
                _, _, res = cached_eval(W)
                return res
            W_sol = brentq(objective, W_lo, W_hi, xtol=max(1e-3, 1e-8 * wash_base_mass), rtol=1e-10, maxiter=80)
            inner, wash_scale, res_sol = cached_eval(W_sol)
        inner, wash_scale, res_sol = cached_eval(W_sol)
        wash_info = {
            "mode": "target_soluble_loss",
            "target_soluble_p2o5_loss_fraction": target_s,
            "target_soluble_p2o5_loss_kg_h": target_s * inner.base.feed_p2o5_kg_h,
            "wash_flow_kg_h": float(W_sol), "wash_flow_t_d": float(W_sol) * 24 / 1000.0,
            "solved": True, "bracket_lo_kg_h": float(W_lo), "bracket_hi_kg_h": float(W_hi),
            "residual_kg_p2o5_h": float(res_sol),
            "wash_feed_input_kg_h": float(wash_base_mass), "wash_scale_factor": float(wash_scale),
            "outer_evaluations": len(trials),
            "note": "Wash flow is solved by Brent's method to meet the target water-soluble P2O5 loss; the entered wash feed flow is only a scaling/initial value in this mode.",
        }

    # ------------------------------------------------------------------
    # Build final streams from the converged inner state.
    # ------------------------------------------------------------------
    base = inner.base
    energy = inner.energy
    wash = inner.wash
    L = base.retained_liquor_kg_h
    W = float(wash_info["wash_flow_kg_h"])
    Tf = energy.flash_temperature_c
    Pf = energy.flash_pressure_bar
    keys = list(registry.keys())

    def zeros() -> Dict[str, float]:
        return {k: 0.0 for k in keys}

    product_acid_moles = dict(inner.bulk_filtrate_moles)
    final_liq_moles = dict(inner.final_cake_liquor_moles)
    recycle_moles = dict(inner.wash_recycle_moles)
    reactor_liq_moles = dict(inner.reactor_liquid_moles)
    dry = {k: base.solid_moles.get(k, 0.0) for k in keys}
    cake_to_wash_moles = {k: dry[k] + L * wash.feed_liquor_composition.get(k, 0.0) / registry.mw(k) for k in keys}
    final_cake_moles = {k: dry[k] + final_liq_moles.get(k, 0.0) for k in keys}
    reactor_slurry_moles = {k: dry[k] + reactor_liq_moles.get(k, 0.0) for k in keys}
    offgas_moles = dict(base.gas_moles)
    offgas_moles["water"] = offgas_moles.get("water", 0.0) + energy.water_evaporated_kg_h / registry.mw("water")
    recycle_stream_moles = {k: recycle_moles.get(k, 0.0) for k in keys}
    # Wash feed streams as scaled for the final wash flow.
    wash_streams_scaled = [s for s in base.feeds_scaled if s.to_unit.startswith("Wash")]

    def mk(name: str, desc: str, moles: Mapping[str, float], phase: str, category: str,
           from_unit: str, to_unit: str) -> Stream:
        s = Stream(name=name, description=desc, temperature_c=Tf, pressure_bar=Pf, phase=phase,
                   category=category, from_unit=from_unit, to_unit=to_unit,
                   moles_kmol_h={k: float(moles.get(k, 0.0)) for k in keys}, registry=registry)
        return s

    reactor_slurry = mk("reactor_slurry", "Slurry leaving attack/digestion after flash cooling", reactor_slurry_moles,
                        "slurry", "internal", "Attack, digestion & flash", "Filtration")
    cake_to_wash = mk("cake_to_wash", "Filter cake before washing (dry solids + retained feed liquor)", cake_to_wash_moles,
                      "solid", "internal", "Filtration", "Countercurrent washing")
    recycle = mk("wash_recycle", "Wash filtrate recycled internally to attack/digestion", recycle_stream_moles,
                 "liquid", "internal", "Countercurrent washing", "Attack & digestion")
    product_acid = mk("product_acid", "Filter acid product (bulk filtrate)", product_acid_moles, "liquid", "product",
                      "Filtration", "Product / downstream")
    gypsum_cake = mk("gypsum_cake", "Final washed gypsum cake (dry solids + final retained liquor)", final_cake_moles,
                     "solid", "product", "Countercurrent washing", "Gypsum disposal / by-product")
    offgas = mk("offgas", "Flash water vapour + CO2 + SiF4 + HF(g)", offgas_moles, "gas", "product",
                "Attack, digestion & flash", "Off-gas treatment")
    product_acid.temperature_c = Tf
    product_acid.pressure_bar = Pf

    # Streams dict and external lists.
    streams: Dict[str, Stream] = {}
    for s in base.feeds_scaled:
        streams[s.name] = s
    streams["reactor_slurry"] = reactor_slurry
    streams["cake_to_wash"] = cake_to_wash
    streams["wash_recycle"] = recycle
    streams["product_acid"] = product_acid
    streams["gypsum_cake"] = gypsum_cake
    streams["offgas"] = offgas

    feed_streams = [s for s in base.feeds_scaled]
    product_streams = [product_acid, gypsum_cake, offgas]
    overall = overall_mass_balance(feed_streams, product_streams)

    # Unit balances.
    attack_in = base.feed_streams + [recycle]
    units = [
        ("Attack, digestion & flash cooler", "Integrated PAR-style reactor + flash; wash filtrate recycled internally.",
         attack_in, [reactor_slurry, offgas]),
        ("Filtration", "Bulk filtrate leaves as product acid; dry solids retain cake liquor L.",
         [reactor_slurry], [product_acid, cake_to_wash]),
        ("Countercurrent washing", f"{int(c.wash_stages)} ideal stage(s); wash filtrate recycles to attack.",
         [cake_to_wash] + wash_streams_scaled, [recycle, gypsum_cake]),
        ("Overall plant boundary", "External feeds vs product acid + final gypsum cake + off-gas.",
         feed_streams, product_streams),
    ]
    unit_rows = unit_mass_balances(units)
    unit_df = pd.DataFrame(unit_rows)

    comp_df = component_balance_table(feed_streams, product_streams, reaction.net_generation_kmol_h, registry)
    elem_df = element_balance_table(feed_streams, product_streams, registry)
    coverage = elemental_coverage(feed_streams, product_streams, registry)

    # ------------------------------------------------------------------
    # Engineering summaries.
    # ------------------------------------------------------------------
    dry_mass = base.dry_solids_mass_kg_h
    wet_cake_mass = gypsum_cake.mass_kg_h()
    cake_moisture_pct = 100.0 * L / wet_cake_mass if wet_cake_mass > 0 else 0.0
    bulk_mass = product_acid.mass_kg_h()
    p2o5_product = inner.product_p2o5_kg_h
    h3po4_product = product_acid.moles_kmol_h.get("h3po4", 0.0) * registry.mw("h3po4")
    mw_p2o5 = registry.mw("p2o5_cocryst")
    p2o5_feed = base.feed_p2o5_kg_h
    apatite_feed_p2o5 = 1.5 * reaction.apatite_fed_kmol_h * mw_p2o5
    attacks = {"attacked_p2o5_kg_h": reaction.p2o5_attacked_kg_h}
    final_cake_p2o5_total = final_cake_moles.get("p2o5_cocryst", 0.0) * mw_p2o5 + 0.5 * final_liq_moles.get("h3po4", 0.0) * mw_p2o5
    # P2O5 in final cake that is not the two modelled solid/liquor forms (e.g. inert P-bearing custom feeds)
    other_cake_p2o5 = 0.0
    other_p_total_cake = sum(final_cake_moles[k] * registry[k].elements.get("P", 0.0) for k in keys) * 0.5 * mw_p2o5
    modelled_cake_p2o5 = final_cake_p2o5_total + 1.5 * final_cake_moles.get("fluorapatite", 0.0) * mw_p2o5
    other_cake_p2o5 = max(0.0, other_p_total_cake - modelled_cake_p2o5)
    losses = compute_loss_summary(
        feed_p2o5_kg_h=p2o5_feed,
        feed_p2o5_from_apatite_kg_h=apatite_feed_p2o5,
        attacked_p2o5_kg_h=reaction.p2o5_attacked_kg_h,
        unattacked_p2o5_kg_h=reaction.p2o5_unattacked_kg_h,
        cocrystallized_p2o5_kg_h=reaction.p2o5_cocryst_kg_h,
        water_soluble_p2o5_kg_h=inner.final_soluble_p2o5_kg_h,
        product_p2o5_kg_h=p2o5_product,
        h3po4_product_kg_h=h3po4_product,
        final_cake_mass_kg_h=wet_cake_mass,
        dry_solids_mass_kg_h=dry_mass,
        other_p2o5_in_final_cake_kg_h=other_cake_p2o5,
    )
    for note in losses.notes:
        diagnostics.append({"level": "warning", "source": "losses", "message": note})

    reactor_slurry_mass = reactor_slurry.mass_kg_h()
    reactor_liq_mass = inner.reactor_liquid_mass_kg_h
    slurry_solids_pct = 100.0 * dry_mass / reactor_slurry_mass if reactor_slurry_mass > 0 else 0.0
    holdup_kg = reactor_slurry_mass * c.residence_time_h
    holdup_t = holdup_kg / 1000.0
    reactor = {
        "reactor_temperature_c": c.reactor_temperature_c,
        "flash_temperature_c": energy.flash_temperature_c,
        "slurry_mass_flow_kg_h": reactor_slurry_mass,
        "slurry_mass_flow_t_d": reactor_slurry_mass * 24.0 / 1000.0,
        "reactor_liquid_mass_kg_h": reactor_liq_mass,
        "dry_solids_mass_kg_h": dry_mass,
        "slurry_solids_wt_pct": slurry_solids_pct,
        "slurry_solids_target_wt_pct": 100.0 * c.slurry_solids_target_wt_fraction,
        "slurry_solids_target_delta_pp": slurry_solids_pct - 100.0 * c.slurry_solids_target_wt_fraction,
        "residence_time_h": c.residence_time_h,
        "slurry_holdup_kg": holdup_kg,
        "slurry_holdup_t": holdup_t,
        "slurry_holdup_m3": (holdup_kg / c.slurry_density_kg_m3) if c.slurry_density_kg_m3 else float("nan"),
        "bulk_filtrate_mass_kg_h": bulk_mass,
        "filter_cake_feed_liquor_mass_kg_h": L,
        "wash_recycle_mass_kg_h": recycle.mass_kg_h(),
        "liquid_inventory_including_recycle_kg_h": reactor_liq_mass,
    }
    if abs(reactor["slurry_solids_target_delta_pp"]) > 2.0:
        diagnostics.append({
            "level": "warning", "source": "reactor",
            "message": (
                f"Calculated slurry solids {slurry_solids_pct:.2f} wt% differs from the target "
                f"{100*c.slurry_solids_target_wt_fraction:.2f} wt% by {reactor['slurry_solids_target_delta_pp']:+.2f} pp. "
                "The target is a design check, not an enforced specification; adjust wash flow, flash duty, or cake liquor ratio."
            ),
        })
    if bulk_mass <= 0:
        raise ValidationError("Product acid flow is zero or negative; check wash/cake-liquor assumptions.")

    # Filtration summary.
    filtration: Dict[str, float] = {
        "dry_solids_kg_h": dry_mass,
        "dry_gypsum_kg_h": dry.get("gypsum", 0.0) * registry.mw("gypsum"),
        "dry_gypsum_t_d": dry.get("gypsum", 0.0) * registry.mw("gypsum") * 24.0 / 1000.0,
        "wet_cake_to_wash_kg_h": cake_to_wash.mass_kg_h(),
        "final_wet_cake_kg_h": wet_cake_mass,
        "final_wet_cake_t_d": wet_cake_mass * 24.0 / 1000.0,
        "cake_liquor_retention_L_kg_h": L,
        "cake_liquor_ratio_kg_per_kg": c.cake_liquor_ratio_kg_per_kg,
        "cake_moisture_wt_pct": cake_moisture_pct,
        "bulk_filtrate_kg_h": bulk_mass,
        "bulk_filtrate_t_d": bulk_mass * 24.0 / 1000.0,
        "reactor_liquid_to_filtrate_pct": 100.0 * bulk_mass / reactor_liq_mass if reactor_liq_mass > 0 else 0.0,
        "p2o5_in_cake_feed_liquor_kg_h": 0.5 * L * wash.feed_liquor_composition.get("h3po4", 0.0) / registry.mw("h3po4") * mw_p2o5,
        "p2o5_in_final_cake_kg_h": losses.p2o5_in_final_cake_kg_h,
        "p2o5_wt_pct_of_wet_cake": losses.p2o5_wt_pct_of_wet_cake,
        "p2o5_wt_pct_of_dry_cake": losses.p2o5_wt_pct_of_dry_cake,
        "filtration_p2o5_recovery_pct": 100.0 * p2o5_product / p2o5_feed if p2o5_feed > 0 else 0.0,
    }
    ruth: Optional[RuthFilterResult] = None
    if scenario.filter.enabled:
        try:
            ruth = solve_ruth_filtration(dry_mass, bulk_mass, p2o5_product, scenario.filter)
            for n in ruth.notes:
                diagnostics.append({"level": "info", "source": "filtration", "message": n})
        except Exception as exc:  # noqa: BLE001
            diagnostics.append({"level": "error", "source": "filtration", "message": f"Ruth sizing failed: {exc}"})
            raise

    # Performance indicators.
    p2o5_t_d = p2o5_product * 24.0 / 1000.0
    rock_feed_mass = sum(s.mass_kg_h() for s in base.feed_streams if any(
        s.name == f.name and f.kind == ROCK for f in enabled_feeds))
    acid_feed_solution_mass = sum(s.mass_kg_h() for s in base.feed_streams if any(
        s.name == f.name and f.kind == ACID for f in enabled_feeds))
    water_in_rock = sum(
        s.moles_kmol_h.get("water", 0.0) * registry.mw("water") for s in base.feed_streams
        if any(s.name == f.name and f.kind == ROCK for f in enabled_feeds)
    )
    water_in_acid = sum(
        s.moles_kmol_h.get("water", 0.0) * registry.mw("water") for s in base.feed_streams
        if any(s.name == f.name and f.kind == ACID for f in enabled_feeds)
    )
    total_fresh_water = W + water_in_acid + water_in_rock
    acid_pure = reaction.acid_fed_pure_kg_h
    performance: Dict[str, float] = {
        "rock_consumption_kg_h": rock_feed_mass,
        "rock_consumption_t_d": rock_feed_mass * 24.0 / 1000.0,
        "sulfuric_acid_solution_kg_h": acid_feed_solution_mass,
        "sulfuric_acid_solution_t_d": acid_feed_solution_mass * 24.0 / 1000.0,
        "sulfuric_acid_pure_kg_h": acid_pure,
        "sulfuric_acid_pure_t_d": acid_pure * 24.0 / 1000.0,
        "sulfuric_acid_excess_kg_h": reaction.acid_excess_kg_h,
        "actual_sulfate_excess_pct": 100.0 * reaction.actual_sulfate_excess_fraction,
        "wash_water_kg_h": W,
        "wash_water_t_d": W * 24.0 / 1000.0,
        "water_in_acid_feed_kg_h": water_in_acid,
        "water_in_rock_feed_kg_h": water_in_rock,
        "total_fresh_water_kg_h": total_fresh_water,
        "total_fresh_water_t_d": total_fresh_water * 24.0 / 1000.0,
        "p2o5_product_kg_h": p2o5_product,
        "p2o5_product_t_d": p2o5_t_d,
        "p2o5_feed_kg_h": p2o5_feed,
        "p2o5_feed_t_d": p2o5_feed * 24.0 / 1000.0,
        "h3po4_product_kg_h": h3po4_product,
        "h3po4_product_t_d": h3po4_product * 24.0 / 1000.0,
        "p2o5_recovery_pct": losses.recovery_pct,
        "total_p2o5_loss_kg_h": losses.total_loss_p2o5_kg_h,
        "unattacked_p2o5_loss_kg_h": losses.unattacked_p2o5_kg_h,
        "cocrystallized_p2o5_loss_kg_h": losses.cocrystallized_p2o5_kg_h,
        "water_soluble_p2o5_loss_kg_h": losses.water_soluble_p2o5_kg_h,
        "unattacked_loss_pct_feed": losses.unattacked_loss_pct_feed,
        "cocrystallized_loss_pct_attacked": losses.cocrystallized_loss_pct_of_attacked,
        "cocrystallized_loss_pct_feed": losses.cocrystallized_loss_pct_feed,
        "water_soluble_loss_pct_feed": losses.water_soluble_loss_pct_feed,
        "total_loss_pct_feed": losses.total_loss_pct_feed,
        "other_loss_pct_feed": losses.other_loss_pct_feed,
        "p2o5_loss_conservation_error_kg_h": losses.conservation_error_kg_h,
        "dry_gypsum_kg_h": filtration["dry_gypsum_kg_h"],
        "dry_gypsum_t_d": filtration["dry_gypsum_t_d"],
        "dry_solids_kg_h": dry_mass,
        "dry_solids_t_d": dry_mass * 24.0 / 1000.0,
        "final_wet_cake_kg_h": wet_cake_mass,
        "final_wet_cake_t_d": wet_cake_mass * 24.0 / 1000.0,
        "gypsum_cake_moisture_wt_pct": cake_moisture_pct,
        "gypsum_factor_t_per_t_p2o5": filtration["dry_gypsum_t_d"] / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "filter_acid_flow_kg_h": bulk_mass,
        "filter_acid_flow_t_d": bulk_mass * 24.0 / 1000.0,
        "filter_acid_p2o5_wt_pct": 100.0 * p2o5_product / bulk_mass if bulk_mass > 0 else 0.0,
        "filter_acid_h3po4_wt_pct": 100.0 * h3po4_product / bulk_mass if bulk_mass > 0 else 0.0,
        "slurry_solids_content_wt_pct": slurry_solids_pct,
        "slurry_solids_target_wt_pct": reactor["slurry_solids_target_wt_pct"],
        "slurry_mass_flow_kg_h": reactor_slurry_mass,
        "slurry_holdup_t": holdup_t,
        "specific_h2so4_pure_t_per_t_p2o5": (acid_pure * 24.0 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "specific_h2so4_solution_t_per_t_p2o5": (acid_feed_solution_mass * 24.0 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "specific_wash_water_t_per_t_p2o5": (W * 24.0 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "specific_total_fresh_water_t_per_t_p2o5": (total_fresh_water * 24.0 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "specific_rock_t_per_t_p2o5": (rock_feed_mass * 24.0 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "reaction_heat_mw": reaction.total_reaction_heat_kw / 1000.0,
        "net_heat_available_mw": energy.net_heat_available_kw / 1000.0,
        "flash_cooling_duty_mw": energy.evaporation_duty_kw / 1000.0,
        "water_evaporated_kg_h": energy.water_evaporated_kg_h,
        "water_evaporated_t_d": energy.water_evaporated_kg_h * 24.0 / 1000.0,
        "water_evaporated_kg_s": energy.water_evaporated_kg_s,
        "specific_flash_duty_gj_per_t_p2o5": (energy.evaporation_duty_kw * 3.6 / 1000.0) / p2o5_t_d if p2o5_t_d > 0 else float("nan"),
        "energy_balance_error_kw": energy.energy_balance_error_kw,
        "mass_balance_error_kg_h": overall["error_kg_h"],
        "mass_balance_error_pct": overall["error_pct"],
        "offgas_mass_flow_kg_h": offgas.mass_kg_h(),
        "offgas_t_d": offgas.mass_kg_h() * 24.0 / 1000.0,
        "co2_offgas_kg_h": offgas.moles_kmol_h.get("co2", 0.0) * registry.mw("co2"),
        "caf2_in_cake_kg_h": final_cake_moles.get("caf2", 0.0) * registry.mw("caf2"),
    }
    if ruth is not None:
        performance.update({
            "filter_area_m2": ruth.filter_area_m2,
            "filter_p2o5_flux_t_m2_day": ruth.p2o5_flux_t_m2_day,
            "filter_form_time_s": ruth.formation_time_s,
            "filter_filtrate_flux_m3_m2_h": ruth.filtrate_flux_m3_m2_h,
        })
    else:
        performance.update({
            "filter_area_m2": float("nan"), "filter_p2o5_flux_t_m2_day": float("nan"),
            "filter_form_time_s": float("nan"), "filter_filtrate_flux_m3_m2_h": float("nan"),
        })



    # ------------------------------------------------------------------
    # Distributions (fluorine, phosphorus, impurities), diagnostics.
    # ------------------------------------------------------------------
    f_dist = {
        "fluorine_released_kmol_f_h": reaction.fluorine_released_kmol_h,
        "fluorine_in_gas_kmol_f_h": reaction.fluorine_to_gas_kmol_h,
        "fluorine_in_sif4_kmol_f_h": 4.0 * reaction.sif4_formed_kmol_h,
        "fluorine_in_hf_gas_kmol_f_h": 1.0 * reaction.hf_gas_kmol_h,
        "fluorine_to_caf2_kmol_f_h": reaction.fluorine_to_cake_kmol_h,
        "fluorine_in_acid_liquor_kmol_f_h": reaction.fluorine_to_acid_kmol_h,
        "fluorine_in_final_cake_liquor_kmol_f_h": (
            final_liq_moles.get("hf", 0.0) * 1.0
        ),
        "fluorine_in_product_acid_kmol_f_h": product_acid.moles_kmol_h.get("hf", 0.0) * 1.0,
        "fluorine_unreleased_in_unattacked_apatite_kmol_f_h": reaction.apatite_unreacted_kmol_h,
        "fluorine_input_total_kmol_f_h": (
            sum(base.feed_moles.get(k, 0.0) * registry[k].elements.get("F", 0.0) for k in keys)
        ),
        "fluorine_gas_fraction_of_released": (
            reaction.fluorine_to_gas_kmol_h / reaction.fluorine_released_kmol_h
            if reaction.fluorine_released_kmol_h > 0 else 0.0
        ),
        "fluorine_cake_fraction_of_released": (
            reaction.fluorine_to_cake_kmol_h / reaction.fluorine_released_kmol_h
            if reaction.fluorine_released_kmol_h > 0 else 0.0
        ),
        "fluorine_acid_fraction_of_released": (
            reaction.fluorine_to_acid_kmol_h / reaction.fluorine_released_kmol_h
            if reaction.fluorine_released_kmol_h > 0 else 0.0
        ),
        "sif4_fraction_of_gas_fluorine_actual": reaction.sif4_fraction_gas_actual,
        "sif4_kg_h": reaction.sif4_formed_kmol_h * registry.mw("sif4"),
        "hf_gas_kg_h": reaction.hf_gas_kmol_h * registry.mw("hf_gas"),
        "caf2_kg_h": reaction.caf2_formed_kmol_h * registry.mw("caf2"),
    }
    # F element balance across external feeds/products (apatite F + inert CaF2 F).
    f_final_cake = sum(
        final_cake_moles.get(k, 0.0) * registry[k].elements.get("F", 0.0) for k in keys
    )
    f_products = (
        f_final_cake
        + sum(product_acid.moles_kmol_h.get(k, 0.0) * registry[k].elements.get("F", 0.0) for k in keys)
        + sum(offgas.moles_kmol_h.get(k, 0.0) * registry[k].elements.get("F", 0.0) for k in keys)
    )
    f_feed = sum(base.feed_moles.get(k, 0.0) * registry[k].elements.get("F", 0.0) for k in keys)
    f_dist["fluorine_feed_kmol_f_h"] = f_feed
    f_dist["fluorine_products_kmol_f_h"] = f_products
    f_dist["fluorine_balance_error_kmol_f_h"] = f_products - f_feed
    f_dist["fluorine_balance_error_pct"] = 100.0 * (f_products - f_feed) / f_feed if f_feed > 0 else 0.0

    special_feed_keys = set(LIQUID_KEYS) | set(GAS_KEYS) | {
        "fluorapatite", "calcite", "silica", "gypsum", "caf2", "p2o5_cocryst",
    }
    impurity_rows: List[dict] = []
    for key in keys:
        if key in special_feed_keys:
            continue
        feed_kg = base.feed_moles.get(key, 0.0) * registry.mw(key)
        acid_kg = product_acid.moles_kmol_h.get(key, 0.0) * registry.mw(key)
        cake_kg = final_cake_moles.get(key, 0.0) * registry.mw(key)
        offgas_kg = offgas.moles_kmol_h.get(key, 0.0) * registry.mw(key)
        accounted = acid_kg + cake_kg + offgas_kg
        if feed_kg <= 1e-12 and accounted <= 1e-12 and key not in scenario.impurity_distribution:
            continue
        impurity_rows.append({
            "component": key, "name": registry[key].name, "formula": registry[key].formula or "",
            "role": registry[key].role, "feed_kg_h": feed_kg,
            "product_acid_kg_h": acid_kg, "final_cake_kg_h": cake_kg, "offgas_kg_h": offgas_kg,
            "liquid_split_assumed": liquid_fractions.get(key, 0.0),
            "fraction_to_product_acid": acid_kg / accounted if accounted > 1e-12 else float("nan"),
            "fraction_to_cake": cake_kg / accounted if accounted > 1e-12 else float("nan"),
            "closure_error_kg_h": accounted - feed_kg,
            "closure_error_pct": 100.0 * (accounted - feed_kg) / feed_kg if feed_kg > 1e-12 else 0.0,
        })
    impurity_df = pd.DataFrame(impurity_rows)
    solid_residuals: List[dict] = []
    for key in ("fluorapatite", "calcite", "silica", "gypsum", "caf2", "co2", "sif4", "hf_gas", "hf"):
        comp = registry[key]
        feed_kg = base.feed_moles.get(key, 0.0) * comp.mw
        gen_kg = reaction.net_generation_kmol_h.get(key, 0.0) * comp.mw
        acid_kg = product_acid.moles_kmol_h.get(key, 0.0) * comp.mw
        cake_kg = final_cake_moles.get(key, 0.0) * comp.mw
        gas_kg = offgas.moles_kmol_h.get(key, 0.0) * comp.mw
        solid_residuals.append({
            "component": key, "feed_kg_h": feed_kg, "reaction_generation_kg_h": gen_kg,
            "product_acid_kg_h": acid_kg, "final_cake_kg_h": cake_kg, "offgas_kg_h": gas_kg,
            "residual_kg_h": acid_kg + cake_kg + gas_kg - (feed_kg + gen_kg),
        })
    distributions: Dict[str, object] = {
        "fluorine": f_dist,
        "impurities": impurity_rows,
        "impurity_closure": (
            {"all_closed": bool(all(abs(r["closure_error_kg_h"]) <= 1e-6 * max(1.0, r["feed_kg_h"]) for r in impurity_rows)),
             "max_abs_error_kg_h": max([abs(r["closure_error_kg_h"]) for r in impurity_rows], default=0.0)}
        ),
        "reactive_and_gas_species": solid_residuals,
        "p2o5": {
            "feed_kg_h": p2o5_feed,
            "product_acid_kg_h": p2o5_product,
            "final_cake_total_kg_h": losses.p2o5_in_final_cake_kg_h,
            "unattacked_apatite_kg_h": losses.unattacked_p2o5_kg_h,
            "cocrystallized_kg_h": losses.cocrystallized_p2o5_kg_h,
            "water_soluble_in_cake_liquor_kg_h": losses.water_soluble_p2o5_kg_h,
            "other_p_bearing_solids_kg_h": losses.other_p2o5_loss_kg_h,
            "final_cake_p2o5_wt_pct_wet": losses.p2o5_wt_pct_of_wet_cake,
            "final_cake_p2o5_wt_pct_dry": losses.p2o5_wt_pct_of_dry_cake,
            "offgas_kg_h": 0.0,
        },
        "p2o5_balance": {
            "input_kg_h": p2o5_feed,
            "accounted_kg_h": p2o5_product + losses.total_loss_p2o5_kg_h,
            "error_kg_h": p2o5_product + losses.total_loss_p2o5_kg_h - p2o5_feed,
        },
    }

    # Collect warnings and information from sub-models.
    for w in energy.warnings:
        diagnostics.append({"level": "warning", "source": "energy", "message": w})
    for msg in reaction.info:
        diagnostics.append({"level": "info", "source": "reactions", "message": msg})
    for msg in wash.notes:
        diagnostics.append({"level": "info", "source": "washing", "message": msg})
    if reaction.acid_limiting:
        diagnostics.append({
            "level": "warning", "source": "reactions",
            "message": "Fixed acid feed limits fluorapatite conversion; carbonate gangue is assumed to consume acid first. "
                       "See limiting_reactant_r1 in the reaction table.",
        })
    if abs(reaction.actual_sulfate_excess_fraction - c.sulfate_excess_fraction) > 1e-6 and c.acid_flow_mode == "target_sulfate_excess":
        diagnostics.append({
            "level": "warning", "source": "reactions",
            "message": "Actual sulfate excess differs from target.",
        })
    # Independent P closure warning.
    if abs(losses.conservation_error_kg_h) > 1e-4 * max(1.0, p2o5_feed):
        diagnostics.append({
            "level": "error", "source": "losses",
            "message": f"P2O5 conservation gap of {losses.conservation_error_kg_h:+.3f} kg/h detected.",
        })
    if abs(f_dist["fluorine_balance_error_kmol_f_h"]) > 1e-6 * max(1.0, f_feed):
        diagnostics.append({
            "level": "error", "source": "reactions",
            "message": f"Fluorine balance gap of {f_dist['fluorine_balance_error_kmol_f_h']:+.6g} kmol F/h detected.",
        })
    for fld, label in (("attack", "Attack & flash"), ("filtration", "Filtration"), ("washing", "Washing"), ("overall", "Overall")):
        row = unit_df.loc[unit_df["unit"].str.lower().str.startswith(fld)] if fld != "overall" else unit_df.loc[unit_df["unit"].str.contains("Overall")]
        if len(row) and abs(float(row.iloc[0]["error_pct"])) > 1e-6:
            diagnostics.append({
                "level": "error", "source": "mass_balance",
                "message": f"{label} mass balance is open by {float(row.iloc[0]['error_kg_h']):+.4f} kg/h "
                           f"({float(row.iloc[0]['error_pct']):+.3e} %).",
            })
    if abs(overall["error_kg_h"]) > 1e-3:
        diagnostics.append({
            "level": "error", "source": "mass_balance",
            "message": f"Overall mass balance is open by {overall['error_kg_h']:+.4f} kg/h ({overall['error_pct']:+.4e} %).",
        })
    if abs(inner.recycle_residual) > 1e-6:
        diagnostics.append({
            "level": "warning", "source": "recycle",
            "message": f"Wash recycle residual is {inner.recycle_residual:.3e} (scaled).",
        })

    # Water balance summary (external feeds vs products) for transparency.
    def water_mass(stream_list: Sequence[Stream]) -> float:
        return sum(s.moles_kmol_h.get("water", 0.0) for s in stream_list) * registry.mw("water")

    water_in = water_mass(feed_streams)
    water_out = water_mass(product_streams)
    water_rxn = reaction.water_net_consumed_kmol_h * registry.mw("water")  # positive = consumed

    convergence = {
        "wash_flow_kg_h": float(W),
        "wash_scale_factor": float(wash_info.get("wash_scale_factor", 1.0)),
        "acid_scale_factor": float(acid_scale),
        "feed_wash_flow_entered_kg_h": float(wash_base_mass),
        "target_soluble_loss_residual_kg_h": float(wash_info.get("residual_kg_p2o5_h", 0.0)),
        "inner_recycle_scaled_residual": float(inner.recycle_residual),
        "energy_balance_status": energy.energy_balance_status,
        "energy_balance_error_kw": float(energy.energy_balance_error_kw),
        "overall_mass_balance_error_kg_h": float(overall["error_kg_h"]),
        "water_feed_external_kg_h": water_in,
        "water_reaction_consumed_kg_h": water_rxn,
        "water_product_kg_h": water_out,
        "water_evaporated_kg_h": energy.water_evaporated_kg_h,
        "water_balance_error_kg_h": water_out - (water_in - water_rxn),
    }

    return SimulationResult(
        scenario=scenario, registry=registry, feeds_scaled=base.feeds_scaled,
        feed_streams=feed_streams, product_streams=product_streams, streams=streams,
        reaction=reaction, energy=energy, washing=wash, losses=losses, ruth_filter=ruth,
        reactor=reactor, filtration=filtration, performance=performance,
        distributions=distributions, overall_balance=overall, unit_balances=unit_df,
        component_balance=comp_df, element_balance=elem_df, elemental_coverage=coverage,
        wash_calculation=wash_info, diagnostics=diagnostics, convergence=convergence,
    )
