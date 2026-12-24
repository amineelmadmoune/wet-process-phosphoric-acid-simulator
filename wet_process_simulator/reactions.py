"""Stoichiometric reaction network and conversion-based reaction calculations.

The network is strictly stoichiometric.  Extents are set by user conversion
inputs (or by acid availability in fixed-feed mode); there are no kinetic rate
constants and no residence-time-to-conversion relationship in this model.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Dict, List, Mapping

from .components import ComponentRegistry
from .inputs import OperatingConditions


@dataclass(frozen=True)
class ReactionSpec:
    key: str
    name: str
    equation: str
    stoich: Mapping[str, float]
    basis: str
    provenance: str


REACTIONS: List[ReactionSpec] = [
    ReactionSpec(
        "R1", "Fluorapatite attack",
        "Ca5(PO4)3F + 5 H2SO4 + 10 H2O -> 3 H3PO4 + 5 CaSO4·2H2O + HF",
        {"fluorapatite": -1, "h2so4": -5, "water": -10, "h3po4": 3, "gypsum": 5, "hf": 1},
        "Extent = attack_efficiency * fluorapatite fed (unless acid-limited).",
        "MaximaLabs PAR guide; balanced atom-for-atom.",
    ),
    ReactionSpec(
        "R2", "Calcite attack",
        "CaCO3 + H2SO4 + H2O -> CaSO4·2H2O + CO2",
        {"calcite": -1, "h2so4": -1, "water": -1, "gypsum": 1, "co2": 1},
        "Extent = calcite_conversion * calcite fed (calcite has first call on acid in fixed-feed mode).",
        "MaximaLabs PAR guide; balanced atom-for-atom.",
    ),
    ReactionSpec(
        "R3", "Silica fluorination",
        "4 HF + SiO2 -> SiF4 + 2 H2O",
        {"hf": -4, "silica": -1, "sif4": 1, "water": 2},
        "Extent limited by gas-destined fluorine and reactive SiO2 availability.",
        "MaximaLabs PAR guide; balanced atom-for-atom.",
    ),
    ReactionSpec(
        "R4", "Calcium fluoride formation (gypsum conversion)",
        "CaSO4·2H2O + 2 HF -> CaF2 + H2SO4 + 2 H2O",
        {"gypsum": -1, "hf": -2, "caf2": 1, "h2so4": 1, "water": 2},
        "Extent = 0.5 * fluorine_to_cake * fluorine released by R1. Represents CaF2 precipitation by diverting Ca and sulfate from gypsum; regenerated H2SO4 reduces fresh acid demand.",
        "Stoichiometric construction required to close Ca, S and F when fluorine is sent to CaF2; see docs/MODEL_EQUATIONS.md.",
    ),
    ReactionSpec(
        "R5", "Co-crystallized P2O5 accounting",
        "2 H3PO4 -> P2O5(co-cryst) + 3 H2O",
        {"h3po4": -2, "p2o5_cocryst": 1, "water": 3},
        "Extent = cocrystallized_fraction_of_attacked * 1.5 * R1 extent. Accounting transfer only.",
        "P2O5-equivalent accounting convention; dehydration enthalpy set to zero by the pseudo-component formation enthalpy.",
    ),
]

HF_SLIP = {"hf": -1.0, "hf_gas": 1.0}


@dataclass
class ReactionResult:
    extents_kmol_h: Dict[str, float]
    acid_scale_factor: float
    acid_limiting: bool
    limiting_reactant_r1: str
    limiting_reactant_r2: str
    actual_sulfate_excess_fraction: float
    acid_net_stoichiometric_kmol_h: float
    acid_fed_kmol_h: float
    acid_excess_kmol_h: float
    acid_net_stoichiometric_kg_h: float
    acid_fed_pure_kg_h: float
    acid_fed_solution_kg_h: float
    acid_excess_kg_h: float
    h2so4_consumed_kg_h: float
    feed_moles_scaled_kmol_h: Dict[str, float]
    net_generation_kmol_h: Dict[str, float]
    reaction_enthalpies_kj_mol: Dict[str, float]
    reaction_heat_kw: Dict[str, float]
    total_reaction_heat_kw: float
    # Reaction summaries
    apatite_fed_kmol_h: float
    apatite_reacted_kmol_h: float
    apatite_unreacted_kmol_h: float
    calcite_fed_kmol_h: float
    calcite_reacted_kmol_h: float
    calcite_unreacted_kmol_h: float
    silica_fed_kmol_h: float
    silica_reacted_kmol_h: float
    silica_unreacted_kmol_h: float
    gypsum_formed_kmol_h: float
    caf2_formed_kmol_h: float
    h3po4_gross_formed_kmol_h: float
    h3po4_net_to_liquid_kmol_h: float
    p2o5_cocryst_formed_kmol_h: float
    co2_formed_kmol_h: float
    water_net_consumed_kmol_h: float
    # Fluorine (kmol F/h)
    fluorine_released_kmol_h: float
    fluorine_to_gas_kmol_h: float
    fluorine_to_cake_kmol_h: float
    fluorine_to_acid_kmol_h: float
    sif4_formed_kmol_h: float
    hf_gas_kmol_h: float
    hf_liquid_kmol_h: float
    sif4_fraction_gas_actual: float
    silica_shortfall_for_sif4_kmol_h: float
    # Phosphorus (kg P2O5/h)
    p2o5_feed_from_apatite_kg_h: float
    p2o5_attacked_kg_h: float
    p2o5_unattacked_kg_h: float
    p2o5_cocryst_kg_h: float
    p2o5_in_h3po4_liquid_kg_h: float
    # Debug/check
    h2so4_regenerated_by_r4_kmol_h: float
    info: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def reaction_enthalpies(registry: ComponentRegistry) -> Dict[str, float]:
    """Standard reaction enthalpy at 298.15 K, kJ per mol of extent."""
    out: Dict[str, float] = {}
    for rxn in REACTIONS:
        dh = 0.0
        for key, nu in rxn.stoich.items():
            comp = registry[key]
            if comp.hf298_kj_mol is None:
                raise ValueError(f"No standard formation enthalpy for {key!r}; cannot compute reaction heat.")
            dh += nu * comp.hf298_kj_mol
        out[rxn.key] = dh
    return out


def stoich_residuals(registry: ComponentRegistry) -> Dict[str, Dict[str, float]]:
    """Elemental residuals of each reaction (should be zero for all built-ins)."""
    return {rxn.key: registry.validate_reaction_elements(rxn.stoich) for rxn in REACTIONS}


def compute_reactions(
    base_feed_moles: Mapping[str, float],
    acid_feed_moles: Mapping[str, float],
    conditions: OperatingConditions,
    registry: ComponentRegistry,
) -> ReactionResult:
    """Compute reaction extents and net generation on the scaled feed basis.

    ``base_feed_moles`` is the sum of all enabled feeds at their entered flow
    (kmol/h); ``acid_feed_moles`` is the contribution of acid-kind feeds at
    their entered flow.  In target sulfate-excess mode the acid feeds are
    rescaled so total H2SO4 meets the target.
    """
    c = conditions
    keys = list(registry.keys())
    info: List[str] = []
    hf298 = reaction_enthalpies(registry)

    X = float(c.attack_efficiency)
    Xc = float(c.calcite_conversion)
    c_cocryst = float(c.cocrystallized_p2o5_fraction_of_attacked)
    fg = max(0.0, float(c.fluorine_to_gas))
    fc = max(0.0, float(c.fluorine_to_cake))
    if fg + fc > 1.0 + 1e-6:
        raise ValueError("fluorine_to_gas + fluorine_to_cake exceeds 1.")
    if fg + fc > 1.0:
        info.append("Fluorine split fractions summed slightly above 1 within tolerance; excess treated as zero acid fluoride and normalized.")
        fc = max(0.0, 1.0 - fg)
    fa = max(0.0, 1.0 - fg - fc)
    sif4_frac_req = float(c.sif4_fraction_of_gas_fluorine)

    n_ap0 = base_feed_moles.get("fluorapatite", 0.0)
    n_cal0 = base_feed_moles.get("calcite", 0.0)
    n_h2so4_base = base_feed_moles.get("h2so4", 0.0)
    n_h2so4_acid = acid_feed_moles.get("h2so4", 0.0)
    n_h2so4_other = n_h2so4_base - n_h2so4_acid
    if n_h2so4_other < -1e-9:
        n_h2so4_other = 0.0

    xi1_des = X * n_ap0
    xi2_des = Xc * n_cal0
    k_caf2 = 0.5 * fc  # mol CaF2 per mol apatite attacked (= mol gypsum diverted per apatite)
    acid_net_des = (5.0 - k_caf2) * xi1_des + xi2_des

    if c.acid_flow_mode == "target_sulfate_excess":
        if n_h2so4_acid <= 0:
            raise ValueError("Target sulfate-excess mode requires H2SO4 in the acid feed.")
        target_acid = acid_net_des * (1.0 + float(c.sulfate_excess_fraction))
        acid_scale = (target_acid - n_h2so4_other) / n_h2so4_acid
        if acid_scale <= 0:
            raise ValueError(
                "Target sulfate-excess acid requirement is zero or negative after accounting for "
                "H2SO4 in non-acid feeds. Check rock feed/conversion or use fixed_feed mode."
            )
        scaled = {k: base_feed_moles.get(k, 0.0) + (acid_scale - 1.0) * acid_feed_moles.get(k, 0.0) for k in keys}
        total_acid = scaled.get("h2so4", 0.0)
        xi1 = xi1_des
        xi2 = xi2_des
        acid_limiting = False
        limiting_r1 = "Fluorapatite (extent fixed by attack_efficiency)"
        limiting_r2 = "Calcite (extent fixed by calcite_conversion)"
        actual_excess = float(c.sulfate_excess_fraction)
    elif c.acid_flow_mode == "fixed_feed":
        acid_scale = 1.0
        scaled = {k: base_feed_moles.get(k, 0.0) for k in keys}
        total_acid = n_h2so4_base
        # Assume carbonate gangue reacts before apatite.  Documented modeling assumption.
        xi2 = min(xi2_des, max(0.0, total_acid))
        remaining = total_acid - xi2
        xi1 = min(xi1_des, max(0.0, remaining / (5.0 - k_caf2)))
        acid_limiting = xi1 < xi1_des - 1e-12
        limiting_r1 = (
            "H2SO4 (acid-limited; carbonate assumed to react first)" if acid_limiting
            else "Fluorapatite (extent fixed by attack_efficiency)"
        )
        limiting_r2 = (
            "Calcite (extent fixed by calcite_conversion)" if xi2 >= xi2_des - 1e-12
            else "H2SO4 (acid-limited)"
        )
        acid_net_tmp = (5.0 - k_caf2) * xi1 + xi2
        actual_excess = total_acid / acid_net_tmp - 1.0 if acid_net_tmp > 1e-15 else float("nan")
    else:
        raise ValueError("Unknown acid_flow_mode.")

    if xi1 < -1e-12 or xi2 < -1e-12:
        raise ValueError("Negative reaction extent computed; check inputs.")
    xi1 = max(0.0, xi1)
    xi2 = max(0.0, xi2)

    # R4: CaF2 from cake-destined fluorine.  All fluorine released by R1 is one F per apatite.
    f_released = xi1
    xi4 = 0.5 * fc * xi1
    n_cocryst = c_cocryst * 1.5 * xi1  # kmol P2O5(cocryst)/h = 0.5 * 3 * xi1 * c

    # R3: gas-destined fluorine to SiF4, limited by reactive silica.
    f_gas_target = fg * f_released
    xi3_requested = f_gas_target * sif4_frac_req / 4.0
    n_silica = scaled.get("silica", 0.0)
    xi3 = min(xi3_requested, max(0.0, n_silica))
    silica_shortfall = max(0.0, xi3_requested - xi3)
    if silica_shortfall > 1e-12:
        info.append(
            f"Reactive silica is insufficient for full SiF4 conversion; {silica_shortfall:.4f} kmol/h equivalent "
            "of gas fluorine remains as HF(g)."
        )
    f_sif4 = 4.0 * xi3
    f_hf_gas = max(0.0, f_gas_target - f_sif4)
    f_cake = 2.0 * xi4
    f_acid = fa * f_released
    # Rounding check; adjust acid fluoride to close F exactly if needed.
    f_balance_gap = f_released - (f_sif4 + f_hf_gas + f_cake + f_acid)
    if abs(f_balance_gap) > 1e-8:
        f_acid += f_balance_gap
    sif4_actual_frac = f_sif4 / f_gas_target if f_gas_target > 1e-15 else 0.0

    extents = {"R1": xi1, "R2": xi2, "R3": xi3, "R4": xi4, "R5": n_cocryst}

    # Net generation vector from R1-R5 plus HF liquid -> gas slip.
    net = {k: 0.0 for k in keys}
    for rxn in REACTIONS:
        xi = extents[rxn.key]
        for k, nu in rxn.stoich.items():
            net[k] += nu * xi
    slip = min(f_hf_gas, max(0.0, net.get("hf", 0.0)))
    net["hf"] -= slip
    net["hf_gas"] = net.get("hf_gas", 0.0) + slip
    f_hf_gas_actual = slip

    h2so4_regenerated = xi4
    acid_net = (5.0 - k_caf2) * xi1 + xi2
    acid_excess = total_acid - acid_net
    # Mass of acid-kind feeds after scaling (using the same MW values as the registry)
    acid_fed_solution_mass = acid_scale * sum(acid_feed_moles.get(k, 0.0) * registry.mw(k) for k in keys)
    acid_pure_mass = total_acid * registry.mw("h2so4")
    acid_net_mass = acid_net * registry.mw("h2so4")
    acid_excess_mass = acid_excess * registry.mw("h2so4")

    heat_kw: Dict[str, float] = {}
    for rxn in REACTIONS:
        xi_mol_s = extents[rxn.key] * 1000.0 / 3600.0
        heat_kw[rxn.key] = -hf298[rxn.key] * xi_mol_s
    total_heat_kw = sum(heat_kw.values())

    mw_p2o5 = registry.mw("p2o5_cocryst")
    p2o5_feed_ap = 1.5 * n_ap0 * mw_p2o5
    p2o5_attacked = 1.5 * xi1 * mw_p2o5
    p2o5_unattacked = 1.5 * (n_ap0 - xi1) * mw_p2o5
    p2o5_cocryst = n_cocryst * mw_p2o5
    h3po4_liq = net.get("h3po4", 0.0)
    p2o5_h3po4_liq = 0.5 * h3po4_liq * mw_p2o5

    # Acid feed mass from scaled acid streams is also returned by flowsheet; here pure acid solution mass
    # is only exact when acid-kind feeds contain H2SO4 + water; generic formula uses all acid-feed moles.
    return ReactionResult(
        extents_kmol_h=extents,
        acid_scale_factor=acid_scale,
        acid_limiting=acid_limiting,
        limiting_reactant_r1=limiting_r1,
        limiting_reactant_r2=limiting_r2,
        actual_sulfate_excess_fraction=float(actual_excess),
        acid_net_stoichiometric_kmol_h=acid_net,
        acid_fed_kmol_h=total_acid,
        acid_excess_kmol_h=acid_excess,
        acid_net_stoichiometric_kg_h=acid_net_mass,
        acid_fed_pure_kg_h=acid_pure_mass,
        acid_fed_solution_kg_h=acid_fed_solution_mass,
        acid_excess_kg_h=acid_excess_mass,
        h2so4_consumed_kg_h=acid_net_mass,
        feed_moles_scaled_kmol_h=scaled,
        net_generation_kmol_h=net,
        reaction_enthalpies_kj_mol=hf298,
        reaction_heat_kw=heat_kw,
        total_reaction_heat_kw=total_heat_kw,
        apatite_fed_kmol_h=n_ap0,
        apatite_reacted_kmol_h=xi1,
        apatite_unreacted_kmol_h=n_ap0 - xi1,
        calcite_fed_kmol_h=n_cal0,
        calcite_reacted_kmol_h=xi2,
        calcite_unreacted_kmol_h=n_cal0 - xi2,
        silica_fed_kmol_h=n_silica,
        silica_reacted_kmol_h=xi3,
        silica_unreacted_kmol_h=n_silica - xi3,
        gypsum_formed_kmol_h=5.0 * xi1 + xi2 - xi4,
        caf2_formed_kmol_h=xi4,
        h3po4_gross_formed_kmol_h=3.0 * xi1,
        h3po4_net_to_liquid_kmol_h=h3po4_liq,
        p2o5_cocryst_formed_kmol_h=n_cocryst,
        co2_formed_kmol_h=xi2,
        water_net_consumed_kmol_h=10.0 * xi1 + xi2 - 2.0 * xi3 - 2.0 * xi4 - 3.0 * n_cocryst,
        fluorine_released_kmol_h=f_released,
        fluorine_to_gas_kmol_h=f_gas_target,
        fluorine_to_cake_kmol_h=f_cake,
        fluorine_to_acid_kmol_h=f_acid,
        sif4_formed_kmol_h=xi3,
        hf_gas_kmol_h=f_hf_gas_actual,
        hf_liquid_kmol_h=max(0.0, net.get("hf", 0.0)),
        sif4_fraction_gas_actual=sif4_actual_frac,
        silica_shortfall_for_sif4_kmol_h=silica_shortfall,
        p2o5_feed_from_apatite_kg_h=p2o5_feed_ap,
        p2o5_attacked_kg_h=p2o5_attacked,
        p2o5_unattacked_kg_h=p2o5_unattacked,
        p2o5_cocryst_kg_h=p2o5_cocryst,
        p2o5_in_h3po4_liquid_kg_h=p2o5_h3po4_liq,
        h2so4_regenerated_by_r4_kmol_h=h2so4_regenerated,
        info=info,
    )
