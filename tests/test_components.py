import math

import pytest

from wet_process_simulator.components import (
    ATOMIC_WEIGHTS, CustomComponentSpec, FormulaError, build_registry, molecular_weight_from_formula, parse_formula,
)


def test_parse_formula_apatite_and_gypsum():
    ap = parse_formula("Ca5(PO4)3F")
    assert ap == {"Ca": 5.0, "P": 3.0, "O": 12.0, "F": 1.0}
    gyp = parse_formula("CaSO4·2H2O")
    assert gyp["Ca"] == 1.0 and gyp["S"] == 1.0
    assert gyp["O"] == 6.0 and gyp["H"] == 4.0
    # Nested groups and square brackets
    assert parse_formula("Ca3(PO4)2") == {"Ca": 3.0, "P": 2.0, "O": 8.0}
    assert parse_formula("K4[Fe(CN)6]")["N"] == 6.0


def test_parse_formula_errors():
    with pytest.raises(FormulaError):
        parse_formula("")
    with pytest.raises(FormulaError):
        parse_formula("Xx2O3")
    with pytest.raises(FormulaError):
        parse_formula("Ca5(PO4")


def test_builtin_molecular_weights_consistent_with_formulas():
    reg = build_registry()
    for key, comp in reg.items():
        assert comp.formula is not None
        assert math.isclose(comp.mw, molecular_weight_from_formula(comp.formula), rel_tol=1e-12), key
    # Key numbers
    assert math.isclose(reg.mw("water"), 18.015, abs_tol=2e-3)
    assert math.isclose(reg.mw("h2so4"), 98.072, abs_tol=2e-3)
    assert math.isclose(reg.mw("gypsum"), 172.164, abs_tol=2e-3)
    assert math.isclose(reg.mw("p2o5_cocryst"), 2 * ATOMIC_WEIGHTS["P"] + 5 * ATOMIC_WEIGHTS["O"], abs_tol=1e-9)
    # P2O5 / H3PO4 mass conversion factor
    assert math.isclose(reg.mw("p2o5_cocryst") / (2 * reg.mw("h3po4")), 0.72425, abs_tol=1e-4)


def test_custom_component_validation_and_non_reactivity():
    reg = build_registry()
    comp = reg.add_custom(CustomComponentSpec(key="baryte", name="Baryte", formula="BaSO4", phase="solid", role="inert_solid"))
    assert comp.is_custom and comp.role == "inert_solid"
    assert math.isclose(comp.mw, molecular_weight_from_formula("BaSO4"), rel_tol=1e-12)
    assert comp.elements == {"Ba": 1.0, "S": 1.0, "O": 4.0}

    # Mismatched MW rejected
    with pytest.raises(ValueError):
        reg.add_custom(CustomComponentSpec(key="bad", name="Bad", formula="BaSO4", mw=100.0))
    # Reactive role rejected for custom components
    with pytest.raises(ValueError):
        reg.add_custom(CustomComponentSpec(key="reactive_x", name="X", formula="NaCl", role="reactive"))
    # Missing both formula and MW rejected
    with pytest.raises(ValueError):
        reg.add_custom(CustomComponentSpec(key="nomw", name="No MW", formula=None, mw=None))
    # Duplicate rejected
    with pytest.raises(ValueError):
        reg.add_custom(CustomComponentSpec(key="baryte", name="Again", formula="BaSO4"))
    # Formula-less pseudo component allowed with MW
    pseudo = reg.add_custom(CustomComponentSpec(key="org_residue", name="Organic residue", mw=250.0, phase="solid"))
    assert pseudo.elements == {} and pseudo.mw == 250.0


def test_build_registry_with_customs():
    reg = build_registry([CustomComponentSpec(key="mgo_custom", name="MgO custom", formula="MgO", phase="solid", role="impurity")])
    assert "mgo_custom" in reg and reg["mgo_custom"].is_custom
