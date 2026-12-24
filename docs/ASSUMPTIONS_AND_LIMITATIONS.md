# Assumptions and Limitations

This simulator is a transparent engineering model built from public reference information and standard thermochemical data. It is not a plant design package, not a kinetic model, and not an electrolyte property package. Every assumption below is either a user-editable input or an explicit model simplification; the report shows the consequences and residuals.

## 1. Scope

- Only the **wet-process phosphoric acid dihydrate (DH) route** is modelled: attack/digestion reactor, flash cooler/evaporator, gypsum filtration, N-stage countercurrent washing with internal wash-filtrate recycle.
- No hemihydrate (HH), anhydrite, concentration/evaporation train, defluorination/scrubbing, clarification, solvent extraction or purification unit is represented.
- Product is filter acid (bulk filtrate). Wash filtrate is an internal recycle to attack, not a second product.
- Required feed kinds are rock, sulfuric acid and wash water. Acid feed must contain H2SO4; wash water must be liquid and cannot contain solids, acids or P-bearing components (the base P2O5 and acid-sizing balances assume P enters with rock and acid strength is set by the acid feed). CO2 is the only gas allowed as a feed component.

## 2. Reaction network and stoichiometry

- The network R1–R5 is a simplified atom-balanced representation of the DH route. It includes fluorapatite attack, calcite attack, silica fluorination, CaF2 formation from gypsum and a P2O5 co-crystallization accounting step.
- **No kinetics are invented.** Fluorapatite and calcite conversions are user inputs; 6 h residence time only sizes slurry holdup. Conversion is not predicted from residence time, temperature, acid concentration, particle size or mixing.
- R4 (CaSO4·2H2O + 2 HF → CaF2 + H2SO4 + 2 H2O) is a stoichiometric construction that closes Ca, S and F when cake-destined fluorine forms CaF2. It diverts gypsum and regenerates H2SO4, reducing fresh acid demand. Real CaF2 precipitation and its effect on gypsum crystal habit are not modelled.
- R5 is an accounting transfer, not a dehydration reaction; its enthalpy is forced to zero via the P2O5 pseudo-component formation enthalpy.
- In `fixed_feed` mode, **calcite is assumed to consume acid before fluorapatite** ("first call"). This priority is a modelling choice; it is not a prediction of competitive dissolution kinetics. If acid is insufficient, fluorapatite conversion is reduced, a warning is issued, and `acid_limiting` is set. The reported target excess does not apply in fixed-feed mode (actual excess is reported instead; it can be negative).
- Real rock impurities (Mg, Al, Fe, Na, K, Cd, U, etc.) are NOT included in the reaction network. Built-in MgO/Fe2O3/Al2O3/CaO and custom components are non-reactive bookkeeping species: no acid consumption, co-crystallization, solubility or activity effects are modelled for them.
- R3 consumes reactive silica only up to availability. If gas-destined fluorine exceeds what silica can fluorinate (or `sif4_fraction_of_gas_fluorine < 1`), the remainder is reported as HF(g). No H2SiF6 formation, fluoride speciation, or off-gas scrubbing is modelled.
- The default F split (7% gas / 43% cake / 50% acid) and SiF4 share are user inputs and are **not claimed to be universal distribution coefficients**. F splits apply to fluorine released by attacked fluorapatite; unattacked apatite keeps its fluorine in the cake.

## 3. P2O5 accounting and losses

- Phosphorus is tracked as P2O5 equivalent: 1 mol P2O5 = 2 mol P; 1 mol H3PO4 = 0.5 mol P2O5 equivalent. H3PO4 mass and P2O5 mass are shown separately (H3PO4 = 1.3808 × P2O5 by mass). Filter-acid wt% in the KPI table is on a P2O5 basis unless explicitly labelled H3PO4.
- Feed P2O5 is computed from fluorapatite in the rock (1.5 mol P2O5 per mol Ca5(PO4)3F). P2O5 from any other P-bearing feed component is not included in the loss accounting; elemental balances would reveal the mismatch, and such feeds should be avoided in the base model.
- Three losses are computed independently and summed: (1) unattacked P2O5 in unreacted apatite, (2) co-crystallized P2O5 (3.0% of attacked P2O5 by default), (3) water-soluble P2O5 in the final cake liquor after washing (1.9% of feed target by default). A small "other" term captures non-built-in P-bearing solids in the cake.
- The P2O5 conservation residual `product + losses − feed` is computed and reported; it is not forced to zero. For the standard network it closes to ~1e-7 kg/h numerically, limited by recycle convergence.
- The reference's 3.0% co-crystallized loss is interpreted on an **attacked-P2O5 basis** (consistent with the PAR recovery equation and displayed 94.13%). The stated 94.2% recovery would require 5.8% total loss; the model reports 94.13% and the 0.07 percentage-point gap explicitly. A feed-basis interpretation of 3.0% would give 5.90% / 94.10%; neither matches 94.2% exactly.

## 4. Flash energy balance

- The reactor + flash cooler is a single integrated enthalpy balance at steady state. External feeds are heated from their inlet temperature to `T_reactor`; internal wash recycle is assumed to return at `T_flash` and cancels. This is why sensible heating of cold make-up feeds can consume a large fraction of the reaction heat.
- Standard formation enthalpies at 298.15 K are used with **no temperature dependence**, no heat of crystallization, constant feed heat capacities, and no heat loss unless the user specifies it. Sensible terms are referenced to reactor temperature; dissolved species heat capacities are represented by the feed cp inputs only.
- H3PO4 solution heat (+143 kJ/kg H3PO4) and H2SO4 dilution heat (−22.7 kJ/kg pure H2SO4) are lumped 298 K values applied to net H3PO4 produced and total pure H2SO4 fed. They are user-editable and chosen to be consistent with the guide's 3.5 MW and −1.1 MW magnitudes; they are not a heat-of-dilution model as a function of acid concentration.
- Flash vapour–liquid equilibrium uses **water only**: Antoine saturation pressure and fresh-water latent heat. The acid liquor is treated as water for VLE, so boiling-point elevation, water activity, HF volatility and electrolyte effects are not predicted. Off-gas water is the evaporation solved from the energy balance; CO2, SiF4 and HF(g) are carried as non-condensable gases.
- In `temperature` mode, `T_flash` controls the flash and a pressure differing from `P_sat(T_flash)` by more than 5% produces a warning. In `pressure` mode, `T_flash = T_sat(P)`; if this exceeds `T_reactor` the scenario is rejected. `T_flash > T_reactor` is rejected in both modes.
- If net heat is negative, evaporation is zero and the deficit is reported (`heat_deficit_no_evaporation`). If liquid water is insufficient, evaporation is capped (`water_limited`) and the unremoved heat remains in the residual. The closed balance therefore reflects a real limitation, not an artificial zero residual.
- The public reference's 50.0 MW attack heat and 26.8 MW "unexplained" term are not internally consistent with a single −464 kJ/mol apatite value; the model reports its own R1–R5 result (49.97 MW) and attributes ~26.1 MW to sensible heating under the assumed 25 °C feed temperatures.

## 5. Filtration

- **Cake retention** `L = r × dry solids` is an empirical bookkeeping assumption, independent of Ruth sizing. It sets cake liquor, product-acid split, soluble P2O5 loss and cake moisture. The reference cake liquor ratio r = 0.40 kg/kg is a calibration assumption because the guide omits it.
- Dry solids include gypsum, unreacted apatite/calcite/silica, CaF2, co-cryst. P2O5 and non-reactive solids routed to the cake. Co-crystallized P2O5 is counted as a solid for cake mass and moisture; its physical state in gypsum is not modelled.
- **Ruth sizing** uses constant-pressure, incompressible-cake filtration with user-supplied α, Rm, ΔP, cycle time and sector fractions. Filtrate density and viscosity are assumed inputs (1,320 kg/m³ and 3.95 mPa·s). The model does not predict α from crystal size distribution, does not model cake compressibility, cloth resistance, wash/dry sector hydraulics or residual moisture physics, and does not feed Ruth sizing back into retention.
- Form, wash and dry fractions must sum to 1; only formation time enters the Ruth area equation. Filtrate-volume basis and dry-solids/cycle basis give the same area by construction.
- Slurry solids at filtration is calculated and compared with 48 wt% but is not forced to it; changing temperature, wash flow, acid excess or conversion moves it.

## 6. Countercurrent washing

- The wash is a true N-stage countercurrent cascade with constant liquor flow L and wash flow W through each stage, ideal perfect mixing on both outlets (`L y_{i-1} + W y_{i+1} = (L+W) y_i`), solved for the full liquid composition vector. It is not N independent dilution steps.
- Stage efficiency below 1 uses a documented shortcut `N_eff = ηN` with linear interpolation between bracketing ideal-stage solutions; it is not a Murphree, mass-transfer or hydraulic model. Non-ideal mixing, entrainment, liquor viscosity changes, gypsum solubility and redissolution/precipitation are ignored.
- The cake liquor composition is assumed uniform and equal to the reactor liquid composition at filtration; no displacement or preferential retention is modelled. r must be > 0 in `target_soluble_loss` mode; with r = 0 there is no liquor to wash (fixed mode reports zero soluble loss).
- Recycle coupling changes reactor liquid inventory and acid strength. The recycle fixed point is solved numerically; convergence failure raises an error rather than returning an approximate answer. In some scenarios (e.g. very low wash water) the water balance is infeasible (recycle cannot supply reaction water consumption and product/cake water); a `ValidationError` explains this. With many stages and a low wash-loss target, the target may be unachievable at the lowest feasible wash flow; this is reported rather than silently moving the target.
- In `target_soluble_loss` mode the entered wash-water feed flow is only a scaling value; the solved wash flow can be substantially different. `fixed_wash_flow` uses the entered flow directly.
- The wash model ignores the effect of dissolved salts on density and viscosity and treats L and W as constant mass flows on every stage.

## 7. Inputs, impurities and custom components

- Feed wt% must sum to 100.00 ± 0.01; small deviations within 0.01 are normalized with a warning. Flow, pressure, temperature, heat capacity and phase are validated.
- Custom components are **non-reactive by construction**; user-supplied role must be `inert_solid`, `impurity`, `dissolved` or `gas`. A formula is parsed with a restricted element table; MW is checked against formula weight within 1%. Formula-less custom components are allowed with MW but reduce elemental coverage (mass and component balances still close; elemental checks are marked INFO).
- Impurity and dissolved-species distributions are user inputs (`impurity_distribution` fraction to product acid, or per-feed `liquid_fraction`). The model does not claim universal distribution coefficients. Defaults: non-reactive solids → cake, dissolved species → liquid, gas species → off-gas. No impurity acid consumption, co-crystallization, solubility or activity is modelled.
- Elements not in the atomic-weight table cannot be parsed in formulas; extend `ATOMIC_WEIGHTS` if new elements are needed.

## 8. Reference case: unpublished inputs and known discrepancies

- Unpublished inputs assumed for the reference case: feed temperatures 25 °C; feed cp 0.90/1.40/4.18 kJ/(kg·K); cake liquor ratio 0.40; filtrate density 1,320 kg/m³; viscosity 3.95 mPa·s; heat loss 0; lumped solution/dilution heats; wash flow solved in target mode. These values are documented in the report and are user-editable.
- The normative 78/13/9 mineral composition gives 32.93 wt% P2O5, not exactly 33 wt%; at 4,830 t/d this gives 1,590.6 t/d P2O5 feed. Product P2O5 at 94.13% recovery is 1,497.2 t/d (guide rounds to ~1,500 t/d).
- The guide's gypsum factor 4.79 t dry gypsum/t P2O5 gives ~7,185 t/d at 1,500 t/d P2O5; the model gives 4.7908 t/t and 7,172.9 t/d at its calculated product rate.
- Filter acid strength (28.67 wt% P2O5 vs 28.4 wt%) and flash evaporation (977 t/d vs 950 t/d) differ modestly because of the assumptions above; both are inside the explicit comparison bands in `performance.KPI_SPECS`. They are not tuned away.
- The reference's attack heat (50.0 MW) and its unexplained 26.8 MW term are not reproducible from the public text alone; the model's 298 K formation-enthalpy network gives 49.97 MW and explains ~26.1 MW by sensible heating. This agreement should be read as consistency under the chosen data, not independent validation of the guide's heat basis.
- Comparison bands in `performance.KPI_SPECS` are deliberately explicit engineering tolerances for an illustrative reference; they are not statistically derived. A deviation is labelled `DEVIATION`, not hidden.

## 9. What would be needed for a plant-grade model

- Rock mineralogy and impurity assays (including P2O5 not in fluorapatite), kinetics or plant conversion correlations versus residence time, temperature, acid strength and particle size.
- Electrolyte thermodynamic model (e.g. OLI/eNRTL or plant data) for water activity, boiling-point elevation, acid activity, gypsum solubility, fluoride speciation and heat of dilution versus concentration.
- Plant feed temperatures and heat-loss data, Cp(T) for all streams, heat of crystallization.
- Cake retention and wash efficiency data versus filter cycle, vacuum, cake thickness and wash ratio; Ruth α, Rm and compressibility from leaf tests.
- Impurity distribution coefficients and acid consumption/crystallization behavior; off-gas scrubbing and fluoride balance around the scrubber.
