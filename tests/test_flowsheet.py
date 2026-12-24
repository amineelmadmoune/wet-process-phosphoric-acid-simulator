import copy
import math

import pytest

from wet_process_simulator.flowsheet import InfeasibleState, solve_flowsheet
from wet_process_simulator.inputs import ValidationError, reference_scenario
from wet_process_simulator.washing import ideal_stage_solute_remaining_fraction


@pytest.fixture(scope="module")
def ref():
    return solve_flowsheet(reference_scenario())


def test_reference_performance_matches_public_guide(ref):
    p = ref.performance
    assert p["rock_consumption_t_d"] == pytest.approx(4830.0, abs=1e-6)
    assert p["p2o5_feed_t_d"] == pytest.approx(1590.59, rel=5e-4)  # normative 32.93 wt%, not forced 33.00
    assert p["p2o5_product_t_d"] == pytest.approx(1497.22, abs=2.0)  # guide ~1,500 t/d
    assert p["filter_acid_p2o5_wt_pct"] == pytest.approx(28.67, abs=0.15)  # guide 28.4 wt%
    assert p["filter_acid_flow_t_d"] == pytest.approx(5221.7, rel=0.02)
    assert p["p2o5_recovery_pct"] == pytest.approx(94.13, abs=0.02)  # guide states 94.2, displayed ~94.1
    assert p["sulfuric_acid_pure_t_d"] == pytest.approx(4188.1, abs=5.0)  # guide ~4,200 t/d pure
    assert p["sulfuric_acid_solution_t_d"] == pytest.approx(4273.6, abs=10.0)  # guide derived 4,285.7 t/d 98 wt%
    assert p["actual_sulfate_excess_pct"] == pytest.approx(2.5, abs=1e-9)
    assert p["gypsum_factor_t_per_t_p2o5"] == pytest.approx(4.7908, abs=0.005)  # guide 4.79 t/t
    assert p["dry_gypsum_t_d"] == pytest.approx(p["gypsum_factor_t_per_t_p2o5"] * p["p2o5_product_t_d"], abs=1.0)
    assert p["dry_gypsum_t_d"] == pytest.approx(7172.85, abs=10.0)
    assert p["slurry_solids_content_wt_pct"] == pytest.approx(48.34, abs=0.15)  # guide 48 wt%
    assert p["slurry_holdup_t"] == pytest.approx(p["slurry_mass_flow_kg_h"] * 6.0 / 1000.0, rel=1e-12)
    assert p["filter_area_m2"] == pytest.approx(226.9, abs=1.0)  # guide ~230 m2
    assert p["filter_p2o5_flux_t_m2_day"] == pytest.approx(6.59, abs=0.1)  # guide ~6.5
    assert p["water_evaporated_t_d"] == pytest.approx(977.5, abs=3.0)  # guide 11.0 kg/s = 950 t/d
    assert p["flash_cooling_duty_mw"] == pytest.approx(26.26, abs=0.1)  # guide 25.6 MW
    assert p["reaction_heat_mw"] == pytest.approx(50.0, abs=0.5)  # guide 50.0 MW
    assert p["mass_balance_error_kg_h"] == pytest.approx(0.0, abs=1e-4)
    assert p["p2o5_loss_conservation_error_kg_h"] == pytest.approx(0.0, abs=1e-3)


def test_reference_losses_and_recovery_gap(ref):
    l = ref.losses
    assert l.unattacked_loss_pct_feed == pytest.approx(1.0, abs=1e-6)
    assert l.cocrystallized_loss_pct_of_attacked == pytest.approx(3.0, abs=1e-6)
    assert l.cocrystallized_loss_pct_feed == pytest.approx(2.97, abs=1e-6)  # 0.99 * 3.0
    assert l.water_soluble_loss_pct_feed == pytest.approx(1.9, abs=1e-3)
    assert l.total_loss_pct_feed == pytest.approx(1.0 + 2.97 + 1.9, abs=1e-3)  # 5.87%, not 5.9%
    assert l.recovery_pct == pytest.approx(94.13, abs=0.01)
    # The stated 94.2% is preserved as a small documented gap, not forced
    assert 94.129 <= l.recovery_pct < 94.20
    assert 94.2 - l.recovery_pct == pytest.approx(0.07, abs=0.01)
    # Independent closure: product + losses = feed
    assert (l.product_p2o5_in_filter_acid_kg_h + l.unattacked_p2o5_kg_h + l.cocrystallized_p2o5_kg_h
            + l.water_soluble_p2o5_kg_h + l.other_p2o5_loss_kg_h) == pytest.approx(l.feed_p2o5_kg_h, abs=1e-3)
    assert l.conservation_error_kg_h == pytest.approx(0.0, abs=1e-3)
    # Weight percentages of cake
    assert l.p2o5_wt_pct_of_wet_cake < l.p2o5_wt_pct_of_dry_cake
    assert l.p2o5_wt_pct_of_dry_cake == pytest.approx(
        100.0 * l.p2o5_in_final_cake_kg_h / ref.filtration["dry_solids_kg_h"], rel=1e-9
    )


def test_mass_component_and_elemental_balances_close(ref):
    ob = ref.overall_balance
    assert ob["status"] == "CLOSED"
    assert abs(ob["error_pct"]) < 1e-8
    assert (ref.unit_balances["status"] == "CLOSED").all()
    assert ref.unit_balances["error_kg_h"].abs().max() < 1e-3
    cb = ref.component_balance
    assert (cb["status"] == "CLOSED").all()
    assert cb["residual_kmol_h"].abs().max() < 1e-4
    # Compare mass totals per component as an additional check
    assert (cb["product_kg_h"] - (cb["feed_kg_h"] + cb["generation_kg_h"])).abs().max() < 1e-2
    assert ref.elemental_coverage["complete"] is True
    eb = ref.element_balance
    assert (eb["status"] == "CLOSED").all()
    assert eb["error_kmol_atoms_h"].abs().max() < 1e-4
    # Every element in the feed appears in products with the same atom flow
    for _, row in eb.iterrows():
        assert row["product_kmol_atoms_h"] == pytest.approx(row["feed_kmol_atoms_h"], rel=1e-8, abs=1e-5)
    # Independent stream mass closure: feed = product acid + cake + off-gas
    m_in = sum(s.mass_kg_h() for s in ref.feed_streams)
    m_out = sum(s.mass_kg_h() for s in ref.product_streams)
    assert m_out == pytest.approx(m_in, rel=1e-10)
    assert set(s.name for s in ref.product_streams) == {"product_acid", "gypsum_cake", "offgas"}


def test_p2o5_versus_h3po4_basis_is_not_confused(ref):
    reg = ref.registry
    prod = ref.streams["product_acid"]
    n_h3po4 = prod.moles_kmol_h["h3po4"]
    p2o5_kg = 0.5 * n_h3po4 * reg.mw("p2o5_cocryst")
    h3po4_kg = n_h3po4 * reg.mw("h3po4")
    assert ref.performance["p2o5_product_kg_h"] == pytest.approx(p2o5_kg, rel=1e-12)
    assert ref.performance["h3po4_product_kg_h"] == pytest.approx(h3po4_kg, rel=1e-12)
    assert h3po4_kg / p2o5_kg == pytest.approx(reg.mw("h3po4") / (0.5 * reg.mw("p2o5_cocryst")), rel=1e-12)
    assert h3po4_kg > p2o5_kg
    mass = prod.mass_kg_h()
    assert ref.performance["filter_acid_p2o5_wt_pct"] == pytest.approx(100.0 * p2o5_kg / mass, rel=1e-12)
    assert ref.performance["filter_acid_h3po4_wt_pct"] == pytest.approx(100.0 * h3po4_kg / mass, rel=1e-12)
    # 28.4 wt% P2O5 corresponds to ~39.2 wt% H3PO4, not 28.4 wt% H3PO4
    assert ref.performance["filter_acid_h3po4_wt_pct"] == pytest.approx(ref.performance["filter_acid_p2o5_wt_pct"] * 1.3802, abs=0.02)


def test_fluorine_distribution_and_closure(ref):
    fd = ref.distributions["fluorine"]
    assert fd["fluorine_balance_error_kmol_f_h"] == pytest.approx(0.0, abs=1e-5)
    assert fd["fluorine_gas_fraction_of_released"] == pytest.approx(0.07, abs=1e-12)
    assert fd["fluorine_cake_fraction_of_released"] == pytest.approx(0.43, abs=1e-12)
    assert fd["fluorine_acid_fraction_of_released"] == pytest.approx(0.50, abs=1e-12)
    assert fd["sif4_fraction_of_gas_fluorine_actual"] == pytest.approx(1.0, abs=1e-12)
    assert fd["hf_gas_kg_h"] == pytest.approx(0.0, abs=1e-12)
    # Fluoride reported to product acid appears as HF in the bulk filtrate
    assert fd["fluorine_in_product_acid_kmol_f_h"] == pytest.approx(
        ref.streams["product_acid"].moles_kmol_h["hf"], rel=1e-9
    )
    assert fd["fluorine_in_product_acid_kmol_f_h"] + fd["fluorine_in_final_cake_liquor_kmol_f_h"] == pytest.approx(
        ref.reaction.fluorine_to_acid_kmol_h, rel=1e-9
    )
    # CaF2 accounts for cake F
    assert 2.0 * ref.reaction.caf2_formed_kmol_h == pytest.approx(ref.reaction.fluorine_to_cake_kmol_h, rel=1e-12)


def test_energy_balance_reference_and_sensible_heating_explanation(ref):
    e = ref.energy
    assert e.energy_balance_status == "closed"
    assert abs(e.energy_balance_error_kw) < 1e-6
    assert e.flash_temperature_c == pytest.approx(75.0)
    assert e.flash_pressure_bar == pytest.approx(0.385)
    # 0.385 bar is essentially water saturation pressure at 75 C -> consistent
    assert abs(e.pressure_consistency_pct) < 1.0
    assert e.latent_heat_kj_kg == pytest.approx(2321.0, abs=0.1)
    assert e.water_evaporated_kg_h == pytest.approx(e.water_evaporated_kg_s * 3600.0, rel=1e-12)
    assert e.evaporation_duty_kw == pytest.approx(e.water_evaporated_kg_h * e.latent_heat_kj_kg / 3600.0, rel=1e-12)
    assert e.net_heat_available_kw == pytest.approx(e.reaction_heat_kw + e.dilution_heat_kw + e.extra_heat_kw
                                                    - e.sensible_heat_kw - e.heat_loss_kw - e.slurry_cooling_sensible_kw, rel=1e-9)
    # Sensible heating of cold feeds is ~26 MW, consistent with the guide's "unexplained" 26.8 MW
    assert 25_000.0 < e.sensible_heat_kw < 27_500.0
    wash_term = [t for t in e.sensible_terms if t.feed == "Wash water"][0]
    assert wash_term.duty_kw > 16_000.0 and wash_term.duty_kw / e.sensible_heat_kw > 0.6
    assert e.slurry_cooling_sensible_kw == 0.0  # reactor and flash both at 75 C
    assert e.heat_loss_kw == 0.0


def test_wash_reference_coupling_and_recycle(ref):
    w = ref.washing
    p = ref.performance
    L = ref.filtration["cake_liquor_retention_L_kg_h"]
    W = ref.wash_calculation["wash_flow_kg_h"]
    assert L == pytest.approx(0.40 * ref.filtration["dry_solids_kg_h"], rel=1e-12)
    assert w.liquid_feed_kg_h == pytest.approx(L, rel=1e-12)
    assert w.wash_liquid_kg_h == pytest.approx(W, rel=1e-12)
    assert w.stages_configured == 3
    assert w.wash_ratio == pytest.approx(W / L, rel=1e-12)
    assert w.ideal_solute_remaining_fraction == pytest.approx(ideal_stage_solute_remaining_fraction(W / L, 3), rel=1e-12)
    # Target-mode wash solve and recycle fixed point residuals
    assert ref.wash_calculation["mode"] == "target_soluble_loss"
    assert abs(ref.wash_calculation["residual_kg_p2o5_h"]) < 1e-3
    assert ref.convergence["inner_recycle_scaled_residual"] < 1e-7
    assert p["water_soluble_loss_pct_feed"] == pytest.approx(1.9, abs=1e-3)
    # Recycle flow is essentially the wash water flow (fresh wash is pure water)
    rec = ref.streams["wash_recycle"]
    assert rec.mass_kg_h() == pytest.approx(W, rel=1e-2)
    h3po4_recycle = rec.moles_kmol_h["h3po4"] * ref.registry.mw("h3po4")
    assert h3po4_recycle > 0.0
    # The bulk product acid is not the wash filtrate: product P2O5 is far below reactor P2O5
    prod_p = ref.performance["p2o5_product_kg_h"]
    reactor_h3po4 = ref.streams["reactor_slurry"].moles_kmol_h["h3po4"]
    reactor_p2o5 = 0.5 * reactor_h3po4 * ref.registry.mw("p2o5_cocryst")
    assert reactor_p2o5 > prod_p
    # Wash stage profiles satisfy the stage balances (already unit-tested) and sum of water balance closes
    assert abs(ref.convergence["water_balance_error_kg_h"]) < 1e-2
    # Off-gas vapour equals energy-balance evaporation plus reaction CO2/SiF4/HF gases
    evap = ref.energy.water_evaporated_kg_h
    offgas = ref.streams["offgas"]
    water_vap = offgas.moles_kmol_h["water"] * ref.registry.mw("water")
    assert water_vap == pytest.approx(evap, rel=1e-9)
    assert ref.performance["offgas_mass_flow_kg_h"] > evap


def test_reference_ruth_filter_sizing(ref):
    r = ref.ruth_filter
    assert r is not None
    assert r.formation_time_s == pytest.approx(18.0)
    assert r.filter_area_m2 == pytest.approx(226.9, abs=1.0)
    assert r.p2o5_flux_t_m2_day == pytest.approx(6.6, abs=0.1)
    t_check = r.ruth_a_s_per_m2 * r.filtrate_volume_per_area_m3_m2 ** 2 + r.ruth_b_s_per_m * r.filtrate_volume_per_area_m3_m2
    assert t_check == pytest.approx(r.formation_time_s, rel=1e-9)
    # Retention L is an independent assumption, not part of Ruth sizing
    assert ref.filtration["cake_liquor_retention_L_kg_h"] == pytest.approx(0.40 * r.dry_solids_kg_h, rel=1e-12)
    assert ref.filtration["dry_solids_kg_h"] == pytest.approx(r.dry_solids_kg_h, rel=1e-12)


def test_all_streams_non_negative_and_composition_basis(ref):
    for name, s in ref.streams.items():
        for k, n in s.moles_kmol_h.items():
            assert n >= -1e-7, (name, k, n)
    # Conductivity: every stream mass equals sum of component masses
    for name, s in ref.streams.items():
        m = s.mass_kg_h()
        assert m == pytest.approx(sum(s.moles_kmol_h.get(k, 0.0) * ref.registry.mw(k) for k in ref.registry.keys()), rel=1e-10)


# ---------------------------------------------------------------------------
# Scenario variants
# ---------------------------------------------------------------------------
def test_fixed_wash_flow_reports_higher_soluble_loss():
    sc = reference_scenario()
    sc.conditions.wash_mode = "fixed_wash_flow"
    for f in sc.feeds:
        if f.kind == "wash_water":
            f.total_kg_per_h = 7000.0 * 1000.0 / 24.0
    res = solve_flowsheet(sc)
    assert res.wash_calculation["mode"] == "fixed_wash_flow"
    assert res.performance["wash_water_t_d"] == pytest.approx(7000.0, rel=1e-9)
    # Less wash water than the ~8,318 t/d needed for 1.9% -> higher soluble loss, lower recovery
    assert res.performance["water_soluble_loss_pct_feed"] > 1.9
    assert res.performance["p2o5_recovery_pct"] < 94.13
    assert res.overall_balance["error_kg_h"] == pytest.approx(0.0, abs=1e-3)
    assert res.losses.conservation_error_kg_h == pytest.approx(0.0, abs=1e-3)
    assert abs(res.convergence["water_balance_error_kg_h"]) < 1e-2
    assert (res.unit_balances["status"] == "CLOSED").all()


def test_more_wash_stages_reduce_required_wash_water_and_concentrate_acid():
    sc3 = reference_scenario()
    r3 = solve_flowsheet(sc3)
    sc4 = copy.deepcopy(sc3)
    sc4.conditions.wash_stages = 4
    r4 = solve_flowsheet(sc4)
    sc2 = copy.deepcopy(sc3)
    sc2.conditions.wash_stages = 2
    r2 = solve_flowsheet(sc2)
    assert r4.performance["wash_water_t_d"] < r3.performance["wash_water_t_d"] < r2.performance["wash_water_t_d"]
    assert r4.performance["filter_acid_p2o5_wt_pct"] > r3.performance["filter_acid_p2o5_wt_pct"] > r2.performance["filter_acid_p2o5_wt_pct"]
    for r in (r2, r4):
        assert r.performance["water_soluble_loss_pct_feed"] == pytest.approx(1.9, abs=1e-3)
        assert abs(r.overall_balance["error_kg_h"]) < 1e-3
        assert r.losses.conservation_error_kg_h == pytest.approx(0.0, abs=1e-3)
        assert r.convergence["inner_recycle_scaled_residual"] < 1e-7


def test_n4_temperature_and_cake_liquor_responses():
    sc = reference_scenario()
    base = solve_flowsheet(sc)
    # Higher cake liquor ratio -> more liquor retained -> more wash water needed, weaker product acid
    sc_hi = copy.deepcopy(sc)
    sc_hi.conditions.cake_liquor_ratio_kg_per_kg = 0.50
    r_hi = solve_flowsheet(sc_hi)
    assert r_hi.performance["wash_water_t_d"] > base.performance["wash_water_t_d"]
    assert r_hi.performance["filter_acid_p2o5_wt_pct"] < base.performance["filter_acid_p2o5_wt_pct"]
    assert r_hi.filtration["cake_liquor_retention_L_kg_h"] > base.filtration["cake_liquor_retention_L_kg_h"]
    # Higher reactor/flash temperature at cold (25 C) feed: extra feed sensible heating
    # outweighs the slightly lower latent heat, so less water evaporates.
    sc_hot = copy.deepcopy(sc)
    sc_hot.conditions.reactor_temperature_c = 85.0
    sc_hot.conditions.flash_temperature_c = 85.0
    sc_hot.conditions.flash_pressure_bar = 0.578  # saturation pressure of water at 85 C
    r_hot = solve_flowsheet(sc_hot)
    assert r_hot.performance["water_evaporated_t_d"] < base.performance["water_evaporated_t_d"]
    assert r_hot.energy.sensible_heat_kw > base.energy.sensible_heat_kw
    assert abs(r_hot.energy.pressure_consistency_pct) < 1.0
    # Reaction temperature above flash temperature: slurry sensible cooling reduces evaporation
    sc_cool = copy.deepcopy(sc)
    sc_cool.conditions.reactor_temperature_c = 85.0
    sc_cool.conditions.flash_temperature_c = 70.0
    r_cool = solve_flowsheet(sc_cool)
    assert r_cool.energy.slurry_cooling_sensible_kw > 0.0
    assert r_cool.performance["water_evaporated_t_d"] < base.performance["water_evaporated_t_d"]
    assert abs(r_cool.overall_balance["error_kg_h"]) < 1e-3


def test_fixed_acid_feed_limitation_end_to_end():
    sc = reference_scenario()
    sc.conditions.acid_flow_mode = "fixed_feed"
    for f in sc.feeds:
        if f.kind == "sulfuric_acid":
            f.total_kg_per_h = 3000.0 * 1000.0 / 24.0
    res = solve_flowsheet(sc)
    assert res.reaction.acid_limiting is True
    assert res.reaction.acid_scale_factor == 1.0
    assert res.performance["sulfuric_acid_solution_t_d"] == pytest.approx(3000.0, rel=1e-9)
    assert res.performance["p2o5_recovery_pct"] < 90.0
    assert res.performance["actual_sulfate_excess_pct"] == pytest.approx(0.0, abs=1e-6)
    # Even when acid-limited, all balances must close without forcing
    assert abs(res.overall_balance["error_kg_h"]) < 1e-3
    assert res.losses.conservation_error_kg_h == pytest.approx(0.0, abs=1e-3)
    assert res.elemental_coverage["complete"] is True
    assert res.element_balance["error_kmol_atoms_h"].abs().max() < 1e-4
    assert (res.unit_balances["status"] == "CLOSED").all()
    # Carbonate reacts first: calcite conversion remains complete
    assert res.reaction.calcite_reacted_kmol_h == pytest.approx(res.reaction.calcite_fed_kmol_h, rel=1e-9)
    assert any(d["source"] == "reactions" and d["level"] == "warning" for d in res.diagnostics)


def test_invalid_wash_target_raises_validation_error():
    sc = reference_scenario()
    sc.conditions.target_soluble_p2o5_loss_fraction = 0.5  # cannot have such a high loss at feasible wash flow
    with pytest.raises(ValidationError):
        solve_flowsheet(sc)


def test_validation_errors_for_bad_feeds():
    sc = reference_scenario()
    sc.feeds[0].components[0].wt_percent = 70.0
    with pytest.raises(ValidationError) as exc:
        solve_flowsheet(sc)
    assert "sum" in str(exc.value).lower()

    sc = reference_scenario()
    sc.feeds[0].components.append(type(sc.feeds[0].components[0])(component="unknownite", wt_percent=0.0))
    # 0 wt% unknown component still fails registry check
    with pytest.raises(ValidationError):
        solve_flowsheet(sc)

    sc = reference_scenario()
    sc.conditions.fluorine_to_gas = 0.7
    sc.conditions.fluorine_to_cake = 0.5
    with pytest.raises(ValidationError):
        solve_flowsheet(sc)

    sc = reference_scenario()
    sc.feeds[1].total_kg_per_h = -5.0
    with pytest.raises(ValidationError):
        solve_flowsheet(sc)

    sc = reference_scenario()
    sc.conditions.wash_stages = 2.5
    with pytest.raises(ValidationError):
        solve_flowsheet(sc)
