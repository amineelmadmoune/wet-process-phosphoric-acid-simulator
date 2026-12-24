import math

import pytest

from wet_process_simulator.washing import ideal_stage_solute_remaining_fraction, solve_countercurrent_wash


def test_ideal_remaining_fraction_formula_and_R_equals_one_limit():
    for R in (0.3, 0.8, 1.0, 1.0000001, 2.1, 5.0):
        for N in (1, 2, 3, 4, 6):
            f = ideal_stage_solute_remaining_fraction(R, N)
            if abs(R - 1.0) < 1e-8:
                assert math.isclose(f, 1.0 / (N + 1), rel_tol=1e-8)
            else:
                assert math.isclose(f, (R - 1) / (R ** (N + 1) - 1), rel_tol=1e-12)
    # Exact limit near R = 1
    assert math.isclose(ideal_stage_solute_remaining_fraction(1.0 + 1e-10, 3), 1 / 4, rel_tol=1e-6)


def test_countercurrent_stage_equations_hold_and_match_closed_form():
    L, W, N = 100.0, 200.0, 3
    feed = {"h3po4": 0.30, "water": 0.70, "h2so4": 0.0}
    wash = {"h3po4": 0.0, "water": 1.0, "h2so4": 0.0}
    keys = ["h3po4", "h2so4", "water"]
    w = solve_countercurrent_wash(L, W, feed, wash, N, 1.0, keys)
    R = W / L
    f = ideal_stage_solute_remaining_fraction(R, N)
    # For a solute absent from the wash: L*yN = f*L*y0 while the recycle carries the
    # remainder W*y1 = (1-f)*L*y0 (overall wash balance L*y0 = L*yN + W*y1).
    assert math.isclose(L * w.final_cake_liquor_composition["h3po4"], f * L * feed["h3po4"], rel_tol=1e-10)
    assert math.isclose(W * w.recycle_liquor_composition["h3po4"], (1.0 - f) * L * feed["h3po4"], rel_tol=1e-10)
    # Water in final cake liquor: L*yN_water + W*y1_water = L*y0_water + W (overall wash balance)
    assert math.isclose(
        L * w.final_cake_liquor_composition["water"] + W * w.recycle_liquor_composition["water"],
        L * feed["water"] + W, rel_tol=1e-10,
    )
    # Stage equations: L*y_{i-1} + W*y_{i+1} = (L+W)*y_i for every component and stage
    prof = w.stage_profiles_kg_h
    assert len(prof) == N
    for comp in keys:
        for i in range(N):
            y_prev = feed[comp] if i == 0 else prof[i - 1][comp]
            y_next = wash[comp] if i == N - 1 else prof[i + 1][comp]
            lhs = L * y_prev + W * y_next
            rhs = (L + W) * prof[i][comp]
            assert math.isclose(lhs, rhs, rel_tol=1e-10, abs_tol=1e-14), (comp, i, lhs, rhs)


def test_countercurrent_is_not_independent_dilution():
    L, W, N = 100.0, 200.0, 3
    feed = {"h3po4": 0.3, "water": 0.7}
    wash = {"h3po4": 0.0, "water": 1.0}
    w = solve_countercurrent_wash(L, W, feed, wash, N, 1.0, ["h3po4", "water"])
    f_cc = w.final_cake_liquor_composition["h3po4"] / feed["h3po4"]
    f_independent = (L / (L + W)) ** N
    assert math.isclose(f_cc, ideal_stage_solute_remaining_fraction(W / L, N), rel_tol=1e-10)
    assert not math.isclose(f_cc, f_independent, rel_tol=1e-2)
    # Countercurrent 3-stage with R=2 retains 5.92% vs 3.70% for three independent dilutions
    assert f_cc > f_independent


def test_more_stages_reduce_loss_at_same_wash_ratio():
    L, W = 100.0, 150.0
    feed = {"h3po4": 0.3, "water": 0.7}
    wash = {"h3po4": 0.0, "water": 1.0}
    losses = [solve_countercurrent_wash(L, W, feed, wash, n, 1.0, ["h3po4", "water"]).final_cake_liquor_composition["h3po4"]
              for n in (1, 2, 3, 4)]
    assert losses[0] > losses[1] > losses[2] > losses[3] > 0


def test_wash_with_solute_in_wash_and_zero_wash():
    L, W, N = 100.0, 100.0, 2
    feed = {"h3po4": 0.2, "h2so4": 0.05, "water": 0.75}
    wash = {"h3po4": 0.0, "h2so4": 0.10, "water": 0.90}
    keys = ["h3po4", "h2so4", "water"]
    w = solve_countercurrent_wash(L, W, feed, wash, N, 1.0, keys)
    # Overall stage mass balance for each component
    for k in keys:
        assert math.isclose(
            L * feed[k] + W * wash[k],
            L * w.final_cake_liquor_composition[k] + W * w.recycle_liquor_composition[k],
            rel_tol=1e-10, abs_tol=1e-14,
        ), k
    # Zero wash water: recycle and final liquor keep feed composition
    w0 = solve_countercurrent_wash(L, 0.0, feed, wash, N, 1.0, keys)
    assert w0.recycle_liquor_composition["h3po4"] == pytest.approx(feed["h3po4"])
    assert w0.final_cake_liquor_composition["h3po4"] == pytest.approx(feed["h3po4"])


def test_stage_efficiency_shortcut_brackets_integer_solutions_and_notes():
    L, W = 100.0, 200.0
    feed = {"h3po4": 0.3, "water": 0.7}
    wash = {"h3po4": 0.0, "water": 1.0}
    w3 = solve_countercurrent_wash(L, W, feed, wash, 3, 1.0, ["h3po4", "water"])
    w2 = solve_countercurrent_wash(L, W, feed, wash, 2, 1.0, ["h3po4", "water"])
    w_half = solve_countercurrent_wash(L, W, feed, wash, 3, 0.5, ["h3po4", "water"])
    assert w_half.effective_stages == 1.5
    assert w_half.notes and "shortcut" in w_half.notes[0]
    # eta=0.5, N=3 -> N_eff=1.5 -> midpoint between N=1 and N=2 solutions (not the N=3 solution)
    w1 = solve_countercurrent_wash(L, W, feed, wash, 1, 1.0, ["h3po4", "water"])
    expected = 0.5 * w1.final_cake_liquor_composition["h3po4"] + 0.5 * w2.final_cake_liquor_composition["h3po4"]
    assert w_half.final_cake_liquor_composition["h3po4"] == pytest.approx(expected, rel=1e-10)
    assert w_half.final_cake_liquor_composition["h3po4"] > w3.final_cake_liquor_composition["h3po4"]


def test_invalid_inputs():
    feed = {"h3po4": 0.3, "water": 0.7}
    with pytest.raises(ValueError):
        solve_countercurrent_wash(100, 100, feed, feed, 0)
    with pytest.raises(ValueError):
        solve_countercurrent_wash(100, 100, feed, feed, 2.5)
    with pytest.raises(ValueError):
        solve_countercurrent_wash(100, 100, feed, feed, 2, 0.0)
    with pytest.raises(ValueError):
        ideal_stage_solute_remaining_fraction(1.5, 0)
