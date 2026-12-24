import math

import pytest

from wet_process_simulator.energy_balance import (
    compute_energy_balance, saturation_temperature_c, water_latent_heat_kj_kg, water_vapor_pressure_bar,
)
from wet_process_simulator.filtration import solve_ruth_filtration
from wet_process_simulator.inputs import EnergyConfig, FilterConfig, OperatingConditions


def test_water_saturation_and_latent_heat_correlations():
    # Antoine: water at 75 C ~ 0.385 bar; 100 C ~ 1.013 bar
    assert math.isclose(water_vapor_pressure_bar(75.0), 0.3855, rel_tol=0.01)
    assert math.isclose(water_vapor_pressure_bar(100.0), 1.01325, rel_tol=0.005)
    assert math.isclose(saturation_temperature_c(0.3855), 75.0, abs_tol=0.3)
    assert math.isclose(saturation_temperature_c(water_vapor_pressure_bar(60.0)), 60.0, abs_tol=0.05)
    # Latent heat table values
    assert math.isclose(water_latent_heat_kj_kg(75.0), 2321.0, rel_tol=1e-6)
    assert math.isclose(water_latent_heat_kj_kg(100.0), 2256.9, rel_tol=1e-6)
    # Outside table, Watson extrapolation remains positive and decreases with T
    assert water_latent_heat_kj_kg(120.0) < water_latent_heat_kj_kg(100.0)
    assert 2000 < water_latent_heat_kj_kg(-10.0) < 2600
    with pytest.raises(ValueError):
        water_vapor_pressure_bar(-100.0)
    with pytest.raises(ValueError):
        saturation_temperature_c(-1.0)


def _energy(feed_terms, q_rxn, **kw):
    return compute_energy_balance(
        feed_terms=feed_terms, q_reaction_kw=q_rxn, h3po4_solution_mass_kg_h=kw.get("h3po4", 0.0),
        h2so4_fed_mass_kg_h=kw.get("h2so4", 0.0), conditions=kw.get("conditions", OperatingConditions()),
        energy=kw.get("energy", EnergyConfig()), base_slurry_mass_kg_h=kw.get("slurry"),
        max_evaporation_kg_h=kw.get("max_evap"),
    )


def test_sensible_heating_and_evaporation_response():
    feeds = [
        {"feed": "rock", "mass_kg_h": 200_000.0, "cp_kj_kg_k": 0.9, "inlet_temperature_c": 25.0},
        {"feed": "wash", "mass_kg_h": 300_000.0, "cp_kj_kg_k": 4.18, "inlet_temperature_c": 25.0},
    ]
    e = _energy(feeds, q_rxn=50_000.0)
    # 26.25 MW sensible for the two streams
    assert math.isclose(e.sensible_heat_kw, (200_000 * 0.9 + 300_000 * 4.18) * 50 / 3600, rel_tol=1e-9)
    assert math.isclose(e.net_heat_available_kw, 50_000.0 - e.sensible_heat_kw, rel_tol=1e-9)
    assert math.isclose(e.water_evaporated_kg_s, e.net_heat_available_kw / e.latent_heat_kj_kg, rel_tol=1e-9)
    assert math.isclose(e.evaporation_duty_kw, e.net_heat_available_kw, rel_tol=1e-9)
    assert abs(e.energy_balance_error_kw) < 1e-8 and e.energy_balance_status == "closed"

    # Warmer wash water reduces sensible heating and increases evaporation
    feeds_warm = [dict(feeds[0]), dict(feeds[1], inlet_temperature_c=65.0)]
    e_warm = _energy(feeds_warm, q_rxn=50_000.0)
    assert e_warm.sensible_heat_kw < e.sensible_heat_kw
    assert e_warm.water_evaporated_kg_h > e.water_evaporated_kg_h

    # Dilution heat and heat loss shift the balance
    e2 = _energy(feeds, q_rxn=50_000.0, h3po4=85_000.0, h2so4=178_000.0,
                 energy=EnergyConfig(heat_loss_kw=500.0))
    q_dil = (85_000.0 * 143.0 - 178_000.0 * 22.7) / 3600.0
    assert math.isclose(e2.dilution_heat_kw, q_dil, rel_tol=1e-9)
    assert math.isclose(e2.net_heat_available_kw, 50_000.0 + q_dil - e.sensible_heat_kw - 500.0, rel_tol=1e-9)


def test_pressure_mode_temperature_and_consistency_warning():
    feeds = [{"feed": "feed", "mass_kg_h": 100_000.0, "cp_kj_kg_k": 2.0, "inlet_temperature_c": 25.0}]
    c_p = OperatingConditions(reactor_temperature_c=85.0, flash_temperature_mode="pressure", flash_pressure_bar=0.3855)
    e = _energy(feeds, q_rxn=20_000.0, conditions=c_p)
    assert math.isclose(e.flash_temperature_c, 75.0, abs_tol=0.3)
    assert math.isclose(e.pressure_consistency_pct, 0.0, abs_tol=0.5)
    assert not e.warnings

    # Temperature mode with inconsistent pressure creates an explicit warning
    c_t = OperatingConditions(reactor_temperature_c=75.0, flash_temperature_c=60.0, flash_pressure_bar=0.3855)
    e2 = _energy(feeds, q_rxn=20_000.0, conditions=c_t)
    assert abs(e2.pressure_consistency_pct) > 5.0
    assert any("saturation pressure" in w for w in e2.warnings)

    # Pressure mode with T_sat above reactor T must fail
    c_bad = OperatingConditions(reactor_temperature_c=60.0, flash_temperature_mode="pressure", flash_pressure_bar=0.5)
    with pytest.raises(ValueError):
        _energy(feeds, q_rxn=20_000.0, conditions=c_bad)
    # Temperature cannot exceed reactor temperature
    with pytest.raises(ValueError):
        _energy(feeds, q_rxn=20_000.0, conditions=OperatingConditions(reactor_temperature_c=70.0, flash_temperature_c=80.0))


def test_heat_deficit_and_evaporation_water_limit_report_residuals():
    feeds = [{"feed": "feed", "mass_kg_h": 100_000.0, "cp_kj_kg_k": 2.0, "inlet_temperature_c": 25.0}]
    deficit = _energy(feeds, q_rxn=100.0)  # far less than sensible heating
    assert deficit.water_evaporated_kg_h == 0.0
    assert deficit.energy_balance_status == "heat_deficit_no_evaporation"
    assert deficit.energy_balance_error_kw < 0
    assert deficit.warnings

    limited = _energy(feeds, q_rxn=50_000.0, max_evap=1000.0)
    assert limited.water_evaporated_kg_h == 1000.0
    assert limited.energy_balance_status == "water_limited"
    assert limited.energy_balance_error_kw > 0  # unremoved heat reported, not hidden
    assert limited.warnings


def test_slurry_cooling_between_temperatures():
    feeds = [{"feed": "feed", "mass_kg_h": 100_000.0, "cp_kj_kg_k": 2.0, "inlet_temperature_c": 75.0}]
    c = OperatingConditions(reactor_temperature_c=80.0, flash_temperature_c=70.0)
    e = _energy(feeds, q_rxn=30_000.0, conditions=c, slurry=500_000.0,
                energy=EnergyConfig(slurry_cp_kj_kg_k=2.8))
    assert math.isclose(e.slurry_cooling_sensible_kw, 500_000.0 * 2.8 * 10.0 / 3600.0, rel_tol=1e-9)
    assert math.isclose(e.net_heat_available_kw, 30_000.0 - e.sensible_heat_kw - e.slurry_cooling_sensible_kw, rel_tol=1e-9)


def test_ruth_equation_and_sizing_identity():
    cfg = FilterConfig(enabled=True)
    r = solve_ruth_filtration(dry_solids_kg_h=299_000.0, bulk_filtrate_kg_h=220_000.0, p2o5_product_kg_h=62_500.0, cfg=cfg)
    # Substituting solved v back into Ruth's equation reproduces t_f
    t_calc = r.ruth_a_s_per_m2 * r.filtrate_volume_per_area_m3_m2 ** 2 + r.ruth_b_s_per_m * r.filtrate_volume_per_area_m3_m2
    assert math.isclose(t_calc, r.formation_time_s, rel_tol=1e-10)
    assert r.formation_time_s == pytest.approx(18.0)
    # c_s definition and area identity
    V_h = 220_000.0 / cfg.filtrate_density_kg_m3
    assert math.isclose(r.solids_per_filtrate_volume_kg_m3, 299_000.0 / V_h, rel_tol=1e-12)
    area = (299_000.0 / 3600.0) * cfg.cycle_s / (r.solids_per_filtrate_volume_kg_m3 * r.filtrate_volume_per_area_m3_m2)
    assert math.isclose(r.filter_area_m2, area, rel_tol=1e-12)
    # Flux is product P2O5 / area, t/(m2 d)
    assert math.isclose(r.p2o5_flux_t_m2_day, 62_500.0 / area * 24.0 / 1000.0, rel_tol=1e-12)
    # A more resistant cake (higher alpha) needs more area
    cfg2 = FilterConfig(enabled=True, specific_resistance_m_per_kg=cfg.specific_resistance_m_per_kg * 2.0)
    r2 = solve_ruth_filtration(299_000.0, 220_000.0, 62_500.0, cfg2)
    assert r2.filter_area_m2 > r.filter_area_m2
    # Parameter inputs must be positive
    with pytest.raises(ValueError):
        solve_ruth_filtration(0.0, 220_000.0, 62_500.0, cfg)
    with pytest.raises(ValueError):
        solve_ruth_filtration(299_000.0, 220_000.0, 62_500.0, FilterConfig(enabled=True, pressure_drop_pa=0.0))
