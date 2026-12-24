import math

import pytest

from wet_process_simulator.components import build_registry
from wet_process_simulator.inputs import OperatingConditions, reference_scenario
from wet_process_simulator.reactions import (
    REACTIONS, compute_reactions, reaction_enthalpies, stoich_residuals,
)


def _base_moles(registry, rock_kg_h, acid_kg_h, rock_comps=None, acid_comps=None):
    rock_comps = rock_comps or {"fluorapatite": 0.78, "calcite": 0.13, "silica": 0.09}
    acid_comps = acid_comps or {"h2so4": 0.98, "water": 0.02}
    total = {k: 0.0 for k in registry.keys()}
    acid = {k: 0.0 for k in registry.keys()}
    for k, w in rock_comps.items():
        total[k] += rock_kg_h * w / registry.mw(k)
    for k, w in acid_comps.items():
        acid[k] += acid_kg_h * w / registry.mw(k)
        total[k] += acid_kg_h * w / registry.mw(k)
    return total, acid


def test_each_reaction_is_atom_balanced():
    reg = build_registry()
    res = stoich_residuals(reg)
    for key, residual in res.items():
        assert residual == {}, f"{key} is not atom balanced: {residual}"
    assert set(res.keys()) == {"R1", "R2", "R3", "R4", "R5"}


def test_reaction_enthalpies_are_finite_and_exothermic_for_attack():
    reg = build_registry()
    h = reaction_enthalpies(reg)
    assert all(math.isfinite(v) for v in h.values())
    # R1, R2 strongly exothermic; R5 accounting transfer is exactly zero.
    assert h["R1"] < -300 and h["R2"] < -100
    assert abs(h["R5"]) < 1e-9


def test_reference_reaction_extents_and_acid_target():
    reg = build_registry()
    rock = 4830.0 * 1000.0 / 24.0
    acid = 4285.714 * 1000.0 / 24.0
    total, acid_moles = _base_moles(reg, rock, acid)
    c = OperatingConditions()
    r = compute_reactions(total, acid_moles, c, reg)

    n_ap = total["fluorapatite"]
    n_cal = total["calcite"]
    assert math.isclose(r.apatite_fed_kmol_h, n_ap, rel_tol=1e-12)
    assert math.isclose(r.extents_kmol_h["R1"], 0.99 * n_ap, rel_tol=1e-12)
    assert math.isclose(r.extents_kmol_h["R2"], n_cal, rel_tol=1e-12)
    assert math.isclose(r.apatite_unreacted_kmol_h, 0.01 * n_ap, rel_tol=1e-12)
    # Target sulfate excess met exactly
    assert math.isclose(r.actual_sulfate_excess_fraction, 0.025, rel_tol=1e-12)
    assert r.acid_limiting is False
    # R4 CaF2 diversion and regenerated acid
    xi1 = r.extents_kmol_h["R1"]
    assert math.isclose(r.extents_kmol_h["R4"], 0.5 * 0.43 * xi1, rel_tol=1e-12)
    assert math.isclose(r.caf2_formed_kmol_h, 0.5 * 0.43 * xi1, rel_tol=1e-12)
    assert math.isclose(r.gypsum_formed_kmol_h, 5 * xi1 + n_cal - r.extents_kmol_h["R4"], rel_tol=1e-12)
    # R3 limited by gas-destined F, with ample silica
    assert math.isclose(r.extents_kmol_h["R3"], 0.07 * xi1 / 4.0, rel_tol=1e-12)
    assert math.isclose(r.sif4_fraction_gas_actual, 1.0, abs_tol=1e-12)
    assert r.hf_gas_kmol_h == 0.0
    # Fluorine split closes on released F
    f_rel = r.fluorine_released_kmol_h
    assert math.isclose(r.fluorine_to_gas_kmol_h / f_rel, 0.07, rel_tol=1e-12)
    assert math.isclose(r.fluorine_to_cake_kmol_h / f_rel, 0.43, rel_tol=1e-12)
    assert math.isclose(r.fluorine_to_acid_kmol_h / f_rel, 0.50, rel_tol=1e-12)
    assert math.isclose(r.fluorine_to_gas_kmol_h + r.fluorine_to_cake_kmol_h + r.fluorine_to_acid_kmol_h, f_rel, rel_tol=1e-12)
    # P2O5 accounting: attacked P2O5 = co-crystallized + P2O5 in liquid H3PO4
    assert math.isclose(r.p2o5_attacked_kg_h, r.p2o5_cocryst_kg_h + r.p2o5_in_h3po4_liquid_kg_h, rel_tol=1e-12)
    # Acid sizing: target = net stoich * 1.025
    assert math.isclose(r.acid_fed_kmol_h, r.acid_net_stoichiometric_kmol_h * 1.025, rel_tol=1e-12)
    assert math.isclose(r.extents_kmol_h["R5"], 1.5 * 0.03 * xi1, rel_tol=1e-12)
    # Reaction heat around the guide's 50 MW for the reference feed
    assert 45.0 < r.total_reaction_heat_kw / 1000.0 < 55.0


def test_fixed_feed_acid_limitation_calcite_first():
    reg = build_registry()
    rock = 100_000.0
    total, acid_moles = _base_moles(reg, rock, acid_kg_h=5_000.0)  # grossly acid-deficient
    c = OperatingConditions(acid_flow_mode="fixed_feed", fluorine_to_cake=0.0, fluorine_to_gas=0.0)
    r = compute_reactions(total, acid_moles, c, reg)
    assert r.acid_limiting is True
    assert r.acid_scale_factor == 1.0
    # Calcite first call: calcite fully converted unless acid is less than calcite demand
    assert math.isclose(r.extents_kmol_h["R2"], min(total["calcite"], total["h2so4"]), rel_tol=1e-12)
    # All acid consumed (no excess) and no negative free acid
    assert r.acid_excess_kmol_h == pytest.approx(0.0, abs=1e-8)
    assert r.apatite_reacted_kmol_h < 0.99 * total["fluorapatite"]
    assert r.apatite_reacted_kmol_h >= 0.0
    assert math.isclose(
        r.apatite_reacted_kmol_h * 5.0 + r.calcite_reacted_kmol_h, total["h2so4"], rel_tol=1e-12
    )


def test_silica_shortfall_produces_hf_gas():
    reg = build_registry()
    rock = 100_000.0
    # No reactive silica in rock, rest apatite/calcite
    total, acid_moles = _base_moles(reg, rock, 120_000.0, rock_comps={"fluorapatite": 0.80, "calcite": 0.20, "silica": 0.0})
    c = OperatingConditions(fluorine_to_gas=0.20, fluorine_to_cake=0.30, sif4_fraction_of_gas_fluorine=1.0)
    r = compute_reactions(total, acid_moles, c, reg)
    assert r.extents_kmol_h["R3"] == 0.0
    assert r.sif4_formed_kmol_h == 0.0
    assert math.isclose(r.hf_gas_kmol_h, 0.20 * r.fluorine_released_kmol_h, rel_tol=1e-12)
    assert r.silica_shortfall_for_sif4_kmol_h > 0
    assert r.info
    # Partial silica: SiF4 fraction < 1, rest HF(g)
    total, acid_moles = _base_moles(reg, rock, 120_000.0, rock_comps={"fluorapatite": 0.80, "calcite": 0.197, "silica": 0.003})
    r2 = compute_reactions(total, acid_moles, OperatingConditions(fluorine_to_gas=0.20, fluorine_to_cake=0.30), reg)
    assert 0 < r2.sif4_fraction_gas_actual < 1
    assert r2.hf_gas_kmol_h > 0
    assert math.isclose(4 * r2.sif4_formed_kmol_h + r2.hf_gas_kmol_h, r2.fluorine_to_gas_kmol_h, rel_tol=1e-12)


def test_caf2_diversion_reduces_acid_demand_and_gypsum():
    reg = build_registry()
    rock = 200_000.0
    acid = 250_000.0
    total, acid_moles = _base_moles(reg, rock, acid)
    base = compute_reactions(total, acid_moles, OperatingConditions(fluorine_to_cake=0.0), reg)
    more = compute_reactions(total, acid_moles, OperatingConditions(fluorine_to_cake=0.43), reg)
    assert more.acid_net_stoichiometric_kmol_h < base.acid_net_stoichiometric_kmol_h
    assert more.acid_fed_kmol_h < base.acid_fed_kmol_h
    assert more.gypsum_formed_kmol_h < base.gypsum_formed_kmol_h
    assert more.caf2_formed_kmol_h > 0
    assert math.isclose(base.gypsum_formed_kmol_h - more.gypsum_formed_kmol_h, more.caf2_formed_kmol_h, rel_tol=1e-12)
    assert math.isclose(base.acid_net_stoichiometric_kmol_h - more.acid_net_stoichiometric_kmol_h, more.caf2_formed_kmol_h, rel_tol=1e-12)


def test_inconsistent_fluorine_split_raises():
    reg = build_registry()
    total, acid = _base_moles(reg, 100_000.0, 120_000.0)
    c = OperatingConditions(fluorine_to_gas=0.6, fluorine_to_cake=0.5)
    with pytest.raises(ValueError):
        compute_reactions(total, acid, c, reg)
