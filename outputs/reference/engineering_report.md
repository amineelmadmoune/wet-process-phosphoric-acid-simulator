# Wet-Process Phosphoric Acid (Dihydrate Route) - Engineering Simulation Report

**Scenario:** Reference case: MaximaLabs 1,500 t/d P2O5 DH line  
**Description:** Calibration/reference case reconstructed from public MaximaLabs documentation. Feed temperatures, wash-water flow, cake liquor ratio and filtrate density are documented assumptions because the public reference omits them.  
**Model basis:** 4,830.0 t/d phosphate rock; all flows calculated from user inputs and model equations.  
**Reference guide:** MaximaLabs, *Wet-process phosphoric acid: dihydrate reactor-filter, 1500 t/d P2O5*, https://maximalabs.io/guides/wet-process-phosphoric-acid-dihydrate  
**Route scope:** dihydrate (DH) attack / flash cooling / filtration / countercurrent gypsum washing only. No hemihydrate, anhydrite, concentration or purification unit is modelled.

## 1. Executive summary

- Phosphate rock feed: **4,830.0 t/d**, containing **1,590.6 t/d P2O5** (calculated from the entered minerals; the normative 78/13/9 wt% fluorapatite/calcite/silica composition gives 32.93 wt% P2O5, versus the guide's rounded 33 wt%).
- Sulfuric acid (98 wt%) feed: **4,273.6 t/d** (**4,188.1 t/d H2SO4**, actual excess **2.500%**).
- Filter acid product: **5,221.7 t/d** containing **1,497.2 t/d P2O5** at **28.67 wt% P2O5** (**39.59 wt% H3PO4**).
- P2O5 recovery: **94.130%**; losses: unattacked **1.000%**, co-crystallized **3.000% of attacked P2O5** (**2.970% of feed**), water-soluble **1.900% of feed**.
- Dry gypsum: **7,172.9 t/d** (**4.791 t dry gypsum/t P2O5**); final wet cake **10,932.4 t/d** at 28.6 wt% liquor.
- Wash water solved for the 1.9% soluble-loss target: **8,317.5 t/d**; internal wash-filtrate recycle **8,317.5 t/d**.
- Flash evaporation: **977.5 t/d** (11.31 kg/s) at **26.26 MW**; reaction heat **49.97 MW**.
- Slurry solids at filtration: **48.34 wt%** (guide: 48 wt%); slurry holdup at 6 h: **4,039 t**.
- Overall mass balance closes to **+3.492e-10 kg/h** (**+4.81e-14%**); P2O5 conservation residual **-4.755e-07 kg/h**; consistency checks: **14/14 PASS**.

Reference comparison in one line: **21/21 KPIs inside the documented comparison bands**, 0 deviation(s). Every comparison row, including its explicit band and reference note, is listed in Section 11; no value is tuned or hidden.

## 2. Scope, basis and provenance

- **Unit basis:** internal calculations use kmol/h and kg/h; results are shown in t/d where useful (24 h/d, 1,000 kg/t).
- **Stoichiometry:** conversion-based reactor network with atom-balanced reactions R1-R5 (Section 4). No kinetic rate constants are invented; the 6 h residence time sizes holdup and is not used to predict conversion.
- **Molecular weights and elements:** derived from the IUPAC atomic-weight table in `components.py` and the molecular formula; elemental balances use the same table, so closure is not masked by rounded literature MWs.
- **Thermochemistry:** standard formation enthalpies at 298.15 K (table in `docs/DATA_PROVENANCE.md`); heats of solution/dilution are lumped, user-editable values consistent with the reference magnitudes.
- **Reference data are treated as an illustrative computational benchmark, not plant data.** Missing reference inputs (feed temperatures, cake liquor ratio, wash flow, filtrate density, heat losses) are explicit user inputs documented in Section 13.
- **No result in this report is hard-coded:** changing feeds, custom components, conversion, splits, wash stages, energy options or filter parameters re-solves the coupled flowsheet and regenerates every table.

## 3. Inputs and operating conditions

### 3.1 Feeds (entered and scaled)

| Feed | Kind | Entered (t/d) | Used (t/d) | T (C) | P (bar) | Phase | cp (kJ/kg/K) | Composition (wt%) |
|---|---|---|---|---|---|---|---|---|
| Phosphate rock | rock | 4,830.0 | 4,830.0 | 25.00 | 1.01 | solid | 0.9 | fluorapatite 78%, calcite 13%, silica 9% |
| Sulfuric acid (98 wt%) | sulfuric_acid | 4,285.7 | 4,273.6 | 25.00 | 1.01 | liquid | 1.40 | h2so4 98%, water 2% |
| Wash water | wash_water | 8,000.0 | 8,317.5 | 25.00 | 1.01 | liquid | 4.18 | water 100% |

In `target_sulfate_excess` mode, the acid feed is rescaled by **0.997170** while preserving its entered H2SO4/water ratio, so the total acid meets the target sulfate excess after calcium-fluoride diversion credit.
In `target_soluble_loss` mode, the entered wash flow is only a scaling value; the actual wash flow is solved by Brent's method to **8,317.51 t/d** (scale 1.039688, residual -3.70e-08 kg P2O5/h).

### 3.2 Operating, energy and filter inputs

| Parameter | Value |
|---|---|
| Reactor temperature (C) | 75.00 |
| Flash temperature in temperature mode (C) | 75.00 |
| Flash pressure (bar) | 0.385 |
| Flash temperature mode | temperature |
| Fluorapatite attack efficiency X (-) | 0.99 |
| Calcite conversion (-) | 1.00 |
| Co-crystallized P2O5 fraction of attacked (-) | 0.03 |
| F split gas/cake/acid (-) | 0.07 / 0.43 / 0.5 |
| SiF4 fraction of gas-destined F (-) | 1.00 |
| Target sulfate excess (-) | 0.025 |
| Acid sizing mode | target_sulfate_excess |
| Residence time for holdup (h) | 6.00 |
| Slurry solids target (-) | 0.48 |
| Cake liquor ratio r (kg liquor/kg dry solids) | 0.4 |
| Countercurrent wash stages N (-) | 3 |
| Wash stage efficiency input (-) | 1.00 |
| Wash mode | target_soluble_loss |
| Target water-soluble P2O5 loss (- of feed) | 0.019 |
| H3PO4 solution heat (kJ/kg H3PO4) | 143.00 |
| H2SO4 dilution heat (kJ/kg pure H2SO4) | -22.70 |
| Heat loss (kW) | 0 |
| Extra heat input (kW) | 0 |
| Slurry heat capacity for Tr->Tf cooling (kJ/kg/K) | 2.80 |
| Specific cake resistance alpha (m/kg) | 144,000,000.0 |
| Medium resistance Rm (1/m) | 1,000,000,000.0 |
| Filtration pressure drop (Pa) | 49,102.7 |
| Filter cycle time (s) | 180.00 |
| Formation fraction of cycle (-) | 0.1 |
| Wash fraction of cycle (-) | 0.45 |
| Dry fraction of cycle (-) | 0.45 |
| Filtrate density (kg/m3) [assumed] | 1,320.0 |
| Filtrate viscosity (Pa.s) [assumed] | 0.00395 |

No impurity-distribution fractions were supplied: non-reactive feed solids report to the cake, while dissolved species report to the liquid unless a split is set in `impurity_distribution` or a feed's `liquid_fraction`.

## 4. Reaction network and stoichiometric reactor

Reaction extents are set by user conversions (or acid availability in fixed-feed mode), never by assumed kinetics. The co-crystallization reaction R5 is a P2O5-accounting transfer (dehydration of 2 H3PO4 to 1 P2O5 + 3 H2O) whose pseudo-component formation enthalpy is set so the transfer carries zero enthalpy.

| ID | Reaction | Balanced equation | Extent (kmol/d) | dHr,298 (kJ/mol extent) | Heat release (MW) |
|---|---|---|---|---|---|
| R1 | Fluorapatite attack | Ca5(PO4)3F + 5 H2SO4 + 10 H2O -> 3 H3PO4 + 5 CaSO4·2H2O + HF | 7,395.9 | -510.23 | 43.68 |
| R2 | Calcite attack | CaCO3 + H2SO4 + H2O -> CaSO4·2H2O + CO2 | 6,273.6 | -108.68 | 7.89 |
| R3 | Silica fluorination | 4 HF + SiO2 -> SiF4 + 2 H2O | 129.43 | 54.56 | -0.081731 |
| R4 | Calcium fluoride formation (gypsum conversion) | CaSO4·2H2O + 2 HF -> CaF2 + H2SO4 + 2 H2O | 1,590.1 | 82.60 | -1.52 |
| R5 | Co-crystallized P2O5 accounting | 2 H3PO4 -> P2O5(co-cryst) + 3 H2O | 332.81 | 0 | -0 |

**Total reaction heat release at 298.15 K: 49.965 MW.** Elemental residuals of every reaction are checked in `tests/test_reactions.py` and are zero to machine precision.

### 4.1 Conversions, limiting reactant and residuals

| Reactant | Reaction | Fed (kmol/h) | Reacted (kmol/h) | Residual (kmol/h) | Conversion (-) | Limiting reactant / basis |
|---|---|---|---|---|---|---|
| fluorapatite | R1 | 311.27 | 308.16 | 3.11 | 0.99 | Fluorapatite (extent fixed by attack_efficiency) |
| calcite | R2 | 261.40 | 261.40 | 0 | 1.00 | Calcite (extent fixed by calcite_conversion) |
| silica | R3 | 301.46 | 5.39 | 296.07 | 0.017889 | Gas-destined fluorine (SiF4 target) and reactive silica availability |
| h2so4 | R1/R2/R4 | 1,779.4 | 1,736.0 | 43.40 | 0.97561 | Fluorapatite (extent fixed by attack_efficiency) |

- R1 limiting basis: Fluorapatite (extent fixed by attack_efficiency)
- R2 limiting basis: Calcite (extent fixed by calcite_conversion)
- R4 CaF2 diversion: 66.25 kmol CaF2/h consumes 66.25 kmol gypsum/h and regenerates 66.25 kmol H2SO4/h, reducing fresh acid demand versus a no-CaF2 stoichiometry.

### 4.2 Reaction products

| Component | Description | kmol/h | kg/h | t/d |
|---|---|---|---|---|
| gypsum | Dry gypsum formed (net of CaF2 diversion) | 1,736.0 | 298,868.8 | 7,172.9 |
| caf2 | CaF2 formed from cake-destined fluorine | 66.25 | 5,172.8 | 124.15 |
| h3po4 | H3PO4 delivered to liquid (net of co-crystallization) | 896.75 | 87,876.0 | 2,109.0 |
| p2o5_cocryst | Co-crystallized P2O5 equivalent | 13.87 | 1,968.4 | 47.24 |
| co2 | CO2 released from calcite | 261.40 | 11,504.0 | 276.10 |
| sif4 | SiF4 formed | 5.39 | 561.28 | 13.47 |
| hf_gas | HF gas slip | 0 | 0 | 0 |
| hf | HF remaining in acid liquor | 154.08 | 3,082.6 | 73.98 |

## 5. Process description and flowsheet

The modelled dihydrate route has four units: (1) stirred attack/digestion reactor where ground rock, 98 wt% sulfuric acid and internally recycled wash filtrate react; (2) flash cooler/evaporator that removes water vapour and gases and cools the slurry to the filtration temperature; (3) constant-pressure gypsum filter that produces bulk filter acid and a cake retaining liquor L = r x dry solids; (4) N-stage countercurrent wash that displaces the retained liquor with fresh water, sends wash filtrate back to attack, and discharges washed gypsum cake.

![Process flow diagram - WPPA dihydrate route](figures/pfd.png)

*Figure 1. WPPA dihydrate PFD generated from the solved scenario (stream values are calculated).*

### 5.1 Stream summary

| ID | Stream | Category | Phase | T (C) | P (bar) | From | To | kg/h | t/d |
|---|---|---|---|---|---|---|---|---|---|
| S1 | Phosphate rock | feed | solid | 25.00 | 1.01 | Feed | Attack & digestion | 201,250.0 | 4,830.0 |
| S2 | Sulfuric acid (98 wt%) | feed | liquid | 25.00 | 1.01 | Feed | Attack & digestion | 178,066.0 | 4,273.6 |
| S3 | Wash water | feed | liquid | 25.00 | 1.01 | Feed | Wash circuit | 346,562.7 | 8,317.5 |
| S4 | reactor_slurry | internal | slurry | 75.00 | 0.385 | Attack, digestion & flash | Filtration | 673,086.2 | 16,154.1 |
| S5 | offgas | product | gas | 75.00 | 0.385 | Attack, digestion & flash | Off-gas treatment | 52,792.5 | 1,267.0 |
| S6 | cake_to_wash | internal | solid | 75.00 | 0.385 | Filtration | Countercurrent washing | 455,515.5 | 10,932.4 |
| S7 | product_acid | product | liquid | 75.00 | 0.385 | Filtration | Product / downstream | 217,570.7 | 5,221.7 |
| S8 | wash_recycle | internal | liquid | 75.00 | 0.385 | Countercurrent washing | Attack & digestion | 346,562.7 | 8,317.5 |
| S9 | gypsum_cake | product | solid | 75.00 | 0.385 | Countercurrent washing | Gypsum disposal / by-product | 455,515.5 | 10,932.4 |

### 5.2 Stream compositions (kg/h)

| ID | Stream | fluorapatite (kg/h) | calcite (kg/h) | silica (kg/h) | h2so4 (kg/h) | water (kg/h) | h3po4 (kg/h) | gypsum (kg/h) | caf2 (kg/h) | hf (kg/h) | sif4 (kg/h) | co2 (kg/h) | p2o5_cocryst (kg/h) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | Phosphate rock | 156,975.0 | 26,162.5 | 18,112.5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| S2 | Sulfuric acid (98 wt%) | 0 | 0 | 0 | 174,504.7 | 3,561.3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| S3 | Wash water | 0 | 0 | 0 | 0 | 346,562.7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| S4 | reactor_slurry | 1,569.8 | 0 | 17,788.5 | 6,667.6 | 198,558.1 | 137,663.2 | 298,868.8 | 5,172.8 | 4,829.1 | 0 | 0 | 1,968.4 |
| S5 | offgas | 0 | 0 | 0 | 0 | 40,727.3 | 0 | 0 | 0 | 0 | 561.28 | 11,504.0 | 0 |
| S6 | cake_to_wash | 1,569.8 | 0 | 17,788.5 | 2,495.6 | 74,318.2 | 51,525.9 | 298,868.8 | 5,172.8 | 1,807.5 | 0 | 0 | 1,968.4 |
| S7 | product_acid | 0 | 0 | 0 | 4,172.0 | 124,239.8 | 86,137.3 | 0 | 0 | 3,021.6 | 0 | 0 | 0 |
| S8 | wash_recycle | 0 | 0 | 0 | 2,411.4 | 292,617.6 | 49,787.3 | 0 | 0 | 1,746.5 | 0 | 0 | 0 |
| S9 | gypsum_cake | 1,569.8 | 0 | 17,788.5 | 84.21 | 128,263.4 | 1,738.7 | 298,868.8 | 5,172.8 | 60.99 | 0 | 0 | 1,968.4 |

## 6. Reactor and flash energy balance

The integrated reactor + flash cooler is solved as one enthalpy balance. External feeds are heated from their inlet temperatures to the reactor temperature; the internal wash recycle returns at the flash temperature and cancels in the overall enthalpy balance. Water evaporation is the unknown solved from the net heat available:

$$Q_{net} = Q_{rxn} + Q_{dil} + Q_{extra} - Q_{sens,feeds} - Q_{loss} - Q_{slurry,cool}$$
$$\dot m_{H2O,evap} = \frac{3600\,Q_{net}}{\Delta h_{vap}(T_{flash})}$$

- Reactor temperature **75.0 C**, flash temperature **75.0 C** (mode `temperature`), pressure **0.3850 bar**.
- Water saturation pressure at flash temperature: **0.3846 bar**; specified pressure differs by **+0.10%**.
- Latent heat used: **2321.00 kJ/kg** (steam-table interpolation / Watson extrapolation; no electrolyte VLE correction).

| Category | Item | MW | Sign convention |
|---|---|---|---|
| sensible | Phosphate rock | 2.52 | positive = heat required by cold feed |
| sensible | Sulfuric acid (98 wt%) | 3.46 | positive = heat required by cold feed |
| sensible | Wash water | 20.12 | positive = heat required by cold feed |
| reaction | R1-R5 reaction heat at 298.15 K | 49.97 | positive = heat released |
| dilution | H3PO4 solution heat + H2SO4 dilution heat | 2.39 | positive = heat released |
| cooling | Slurry sensible cooling (reactor -> flash T) | 0 | positive = heat released |
| extra | Extra heat input (user) | 0 | positive = heat input |
| loss | Heat loss (user) | 0 | positive = heat lost |
| summary | Net heat available for flash evaporation | 26.26 | positive = available |
| summary | Flash evaporation duty | 26.26 | positive = duty |
| summary | Flash energy-balance error | 0 | residual |

Sensible heating terms:

| Feed | Mass (kg/h) | cp (kJ/kg/K) | T in (C) | T target (C) | Duty (kW) |
|---|---|---|---|---|---|
| Phosphate rock | 201,250.0 | 0.9 | 25.0 | 75.0 | 2,515.6 |
| Sulfuric acid (98 wt%) | 178,066.0 | 1.4 | 25.0 | 75.0 | 3,462.4 |
| Wash water | 346,562.7 | 4.2 | 25.0 | 75.0 | 20,119.9 |

**Result:** evaporation **40,727.3 kg/h** (11.313 kg/s, 977.5 t/d), flash duty **26.258 MW**, energy-balance residual **+0.000e+00 kW** (status `closed`).

### 6.1 Reconciliation with the reference heat summary

The public reference lists +50.0 MW attack heat, -1.1 MW sulfuric acid dilution, +3.5 MW phosphoric acid solution heat, 25.6 MW flash cooling, and an unexplained 26.8 MW. Two inconsistencies are documented rather than forced away:

1. The reference's 50.0 MW at 86.47 mol/s apatite implies about -578 kJ/mol apatite, whereas -464 kJ/mol gives about 40.1 MW. This model's atom-balanced R1-R5 network gives about 50.0 MW from standard formation enthalpies because it includes calcite attack, silica fluorination, CaF2 formation and the HF(aq) state; the exact basis of the public 50.0 MW is not reproducible from the public text alone.
2. The 26.8 MW gap is largely explained here by sensible heating of cold external feeds, dominated by the large wash-water flow being heated from its assumed 25 C to the reactor temperature. With feed temperatures unpublished, that explanation rests on an explicit assumption; the sensible term is reported separately above.

## 7. Filtration (Ruth constant-pressure sizing and cake retention)

Filtration separates two distinct models that are often conflated:

- **Cake retention (separation bookkeeping):** the cake leaves with liquor mass **L = r x dry solids**, with r a user input. This empirical ratio fixes the soluble P2O5 sent to washing and the liquor split between product acid and cake.
- **Ruth sizing (equipment):** constant-pressure cake formation solves `(mu alpha c_s / (2 dP)) v^2 + (mu Rm / dP) v = t_f`, with `t_f = cycle x formation fraction`, `c_s = dry solids flow / bulk filtrate volumetric flow`, and `A = (dry solids/cycle)/(c_s v)`. The area from the filtrate-volume balance is identical by construction; the reported area is their mean.

| Item | Value | Units | Note |
|---|---|---|---|
| dry solids | 325,368.2 | kg/h | gypsum + unreacted solids + CaF2 + co-cryst. P2O5 |
| dry gypsum (CaSO4.2H2O) | 298,868.8 | kg/h |  |
| bulk filtrate (product acid) | 217,570.7 | kg/h | reactor liquor minus retained cake liquor |
| retained cake liquor L | 130,147.3 | kg/h | r x dry solids; empirical retention, independent of Ruth sizing |
| cake liquor ratio r | 0.4 | kg/kg dry solids | user input |
| final wet cake | 455,515.5 | kg/h |  |
| final cake moisture (liquor mass fraction) | 28.57 | wt% |  |
| P2O5 in final cake | 3,890.3 | kg P2O5/h | unattacked + co-cryst. + water-soluble + other P solids |
| P2O5 in final cake (dry basis) | 1.20 | wt% of dry solids |  |
| P2O5 in final cake (wet basis) | 0.85405 | wt% of wet cake |  |
| filter type | tilting_pan |  | Ruth constant-pressure sizing |
| specific cake resistance alpha | 144,000,000.0 | m/kg | user input |
| medium resistance Rm | 1,000,000,000.0 | 1/m | user input |
| pressure drop | 49,102.7 | Pa | user input |
| filtrate viscosity | 0.00395 | Pa.s | user input |
| filtrate density | 1,320.0 | kg/m3 | assumed input; guide does not publish it |
| cycle time | 180.00 | s |  |
| formation time | 18.00 | s | cycle x formation fraction |
| c_s (dry solids per filtrate volume) | 1,974.0 | kg/m3 | based on bulk filtrate flow |
| Ruth a coefficient | 11,433.3 | s/m2 | mu*alpha*c_s/(2*dP) |
| Ruth b coefficient | 80.44 | s/m | mu*Rm/dP |
| v (filtrate volume per area during formation) | 0.036316 | m3/m2 |  |
| filter area | 226.94 | m2 | dry-solids/cycle basis; equals filtrate-volume basis by construction |
| P2O5 flux | 6.60 | t P2O5/(m2 d) | product P2O5 / area |
| filtrate flux | 0.72631 | m3/(m2 h) | bulk filtrate volume / area |

**Filter sizing result:** area **226.9 m2**, P2O5 flux **6.60 t P2O5/(m2 d)**, filtrate flux **0.73 m3/(m2 h)**, cake formation solids flux **1,434 kg/(m2 h)**.

Ruth parameters alpha, Rm, viscosity and filtrate density are user inputs; the model does not predict them from crystal size distribution, and wash/dry sector hydraulics are not solved separately (their time fractions only set `t_f`).

## 8. 3-stage countercurrent washing

The wash is a true N-stage countercurrent cascade, not N independent dilutions. Each ideal stage is perfectly mixed on both liquid outlets, which are in equilibrium (equal composition): `L y_{i-1} + W y_{i+1} = (L + W) y_i` with `y_0` the feed cake-liquor composition and `y_{N+1}` the fresh wash composition. The full liquid vector (water, H3PO4, excess H2SO4, HF and any dissolved species) is solved stage by stage. For a solute absent from the wash, the remaining fraction is `f = (R - 1)/(R^(N+1) - 1)` with `R = W/L`.

| Item | Value | Units | Note |
|---|---|---|---|
| wash mode | target_soluble_loss |  | Wash flow is solved by Brent's method to meet the target water-soluble P2O5 loss; the entered wash feed flow is only a scaling/initial value in this mode. |
| wash stages configured | 3 | - | Ideal countercurrent stages |
| stage efficiency input | 1.00 | - | 1.0 = exact ideal stages; <1 = N_eff = eta*N shortcut |
| effective stages | 3.00 | - |  |
| retained cake liquor L | 130,147.3 | kg/h | r x dry solids |
| wash liquid flow W | 346,562.7 | kg/h | fresh wash water + any dissolved wash-feed species |
| wash ratio R = W/L | 2.66 | - |  |
| ideal solute remaining fraction f | 0.033744 | - | f = (R-1)/(R^(N+1)-1), continuous limit 1/(N+1) at R = 1 |
| wash water flow | 8,317.5 | t/d |  |
| wash recycle flow | 346,562.7 | kg/h | internal recycle to attack |
| recycle H3PO4 | 49,787.3 | kg/h |  |
| recycle P2O5 equivalent | 36,058.1 | kg P2O5/h |  |
| water-soluble P2O5 in final cake | 1,259.2 | kg/h |  |
| water-soluble P2O5 loss | 1.90 | % of feed |  |
| target soluble loss | 0.019 | fraction of feed |  |
| target solve residual | -3.6951e-08 | kg/h |  |
| recycle fixed-point scaled residual | 6.6718e-12 | - |  |

Coupling and recycle: the wash filtrate (stage-1 overflow, W x y_1) is recycled internally to attack/digestion. The recycle changes reactor liquid inventory and acid strength, so wash flow, recycle composition and flash evaporation are solved simultaneously: for each trial wash flow the recycle fixed point is converged, the energy balance is updated with the scaled wash feed, and the resulting water-soluble P2O5 loss is compared with the target (Brent's method in `target_soluble_loss` mode).

Stage liquid compositions (ideal stages, mass fraction of total liquid):

| Stage | h2so4 | h3po4 | hf | water |
|---|---|---|---|---|
| 1.00 | 0.00695808 | 0.14366 | 0.00503946 | 0.844342 |
| 2.00 | 0.00237003 | 0.0489329 | 0.00171652 | 0.946981 |
| 3.00 | 0.000647046 | 0.0133592 | 0.000468629 | 0.985525 |

## 9. Fluorine, impurity and phosphorus distributions

### 9.1 Fluorine

Of the fluorine released by attacked apatite, user fractions report to gas, cake and acid liquor. Gas-destined F forms SiF4 to the extent reactive silica is available; any shortfall becomes HF(g). Cake-destined F forms CaF2 by R4, diverting gypsum and regenerating sulfuric acid. Unattacked apatite keeps its fluorine.

| Item | Value |
|---|---|
| fluorine_released_kmol_f_h | 308.16 |
| fluorine_in_gas_kmol_f_h | 21.57 |
| fluorine_in_sif4_kmol_f_h | 21.57 |
| fluorine_in_hf_gas_kmol_f_h | 0 |
| fluorine_to_caf2_kmol_f_h | 132.51 |
| fluorine_in_acid_liquor_kmol_f_h | 154.08 |
| fluorine_in_final_cake_liquor_kmol_f_h | 3.05 |
| fluorine_in_product_acid_kmol_f_h | 151.03 |
| fluorine_unreleased_in_unattacked_apatite_kmol_f_h | 3.11 |
| fluorine_input_total_kmol_f_h | 311.27 |
| fluorine_gas_fraction_of_released | 0.07 |
| fluorine_cake_fraction_of_released | 0.43 |
| fluorine_acid_fraction_of_released | 0.5 |
| sif4_fraction_of_gas_fluorine_actual | 1.00 |
| sif4_kg_h | 561.28 |
| hf_gas_kg_h | 0 |
| caf2_kg_h | 5,172.8 |
| fluorine_feed_kmol_f_h | 311.27 |
| fluorine_products_kmol_f_h | 311.27 |
| fluorine_balance_error_kmol_f_h | -1.1513e-09 |
| fluorine_balance_error_pct | -3.6987e-10 |

### 9.2 Impurities and other tracked components

Non-phosphate impurity components are tracked as bookkeeping species without universal distribution coefficients: no impurity acid consumption or co-crystallization is assumed unless the user adds a custom reaction (not available for custom components by design). Splits are user-specified via `impurity_distribution` or feed `liquid_fraction`; default solids report to the cake and liquids/dissolved species to the liquid. This is a mass-tracking framework, not a solubility or activity model.

_No non-reactive or impurity components with positive flow are present in this scenario; the impurity framework is therefore inactive. Add an impurity solid (e.g. MgO, Fe2O3) or a custom component to exercise it._

### 9.3 Phosphorus on a P2O5-equivalent basis

Phosphorus is tracked as P2O5 equivalent: 1 mol P2O5 contains 2 mol P and 1 mol H3PO4 contains 0.5 mol P2O5 equivalent. H3PO4 mass and P2O5 mass are shown separately throughout (H3PO4 = P2O5 x 2 x 97.994/141.943 = 1.3808 x P2O5).

| Item | kg/h | t/d | % of feed (or wt% where noted) | Note |
|---|---|---|---|---|
| P2O5 feed (from elements/formulas) | 66,274.6 | 1,590.6 | 100.00 |  |
| P2O5 in fluorapatite feed | 66,274.6 | 1,590.6 | 100.00 | 1.5 mol P2O5 per mol Ca5(PO4)3F |
| Unattacked P2O5 loss | 662.75 | 15.91 | 1.00 | apatite P2O5 not reacted (1 - X) |
| Co-crystallized P2O5 loss | 1,968.4 | 47.24 | 2.97 | 3.000% of attacked P2O5 (reference 3.0% basis) |
| Water-soluble P2O5 loss (cake liquor) | 1,259.2 | 30.22 | 1.90 | H3PO4 left in final wash cake liquor, expressed as P2O5 |
| Other P-bearing solids in cake | 0 | 0 | 0 | zero for standard fluorapatite/calcite/silica feed |
| Total P2O5 loss | 3,890.3 | 93.37 | 5.87 | sum of the independently calculated losses |
| Recovered P2O5 in filter acid | 62,384.3 | 1,497.2 | 94.13 | product P2O5 / feed P2O5 |
| Conservation residual (product + losses - feed) | -4.7553e-07 | -1.1413e-08 | -7.1751e-10 | computed independently; not forced to zero |
| P2O5 in final cake (all forms) | 3,890.3 | 93.37 | 5.87 | unattacked + co-cryst. + water-soluble + other |
| P2O5 concentration in wet final cake | n/a | n/a | 0.85405 | wt% (not % of feed) |
| P2O5 concentration in dry final cake | n/a | n/a | 1.20 | wt% (not % of feed) |

Three distinct P losses are calculated independently and summed, and the conservation residual is computed without a plug term:

1. **Unattacked P2O5:** 1.5 x (apatite fed - apatite reacted) x MW(P2O5).
2. **Co-crystallized P2O5:** 0.5 x 3 x c x extent_R1 x MW(P2O5), i.e. fraction c of attacked P2O5 (2 H3PO4 -> P2O5 + 3 H2O).
3. **Water-soluble P2O5:** H3PO4 in the final retained cake liquor after N-stage washing, expressed as P2O5.

Recovery = product P2O5 / feed P2O5 = **94.1300%**; conservation residual **-4.755e-07 kg P2O5/h**.

![P2O5 distribution](figures/losses.png)

## 10. Mass, component and elemental balances

### 10.1 Unit and overall mass balances

| Unit | Description | Inlets | Outlets | In (kg/h) | Out (kg/h) | Error (kg/h) | Error (%) | Status |
|---|---|---|---|---|---|---|---|---|
| Attack, digestion & flash cooler | Integrated PAR-style reactor + flash; wash filtrate recycled internally. | Phosphate rock, Sulfuric acid (98 wt%), wash_recycle | reactor_slurry, offgas | 725,878.8 | 725,878.8 | 3.4925e-10 | 4.8114e-14 | CLOSED |
| Filtration | Bulk filtrate leaves as product acid; dry solids retain cake liquor L. | reactor_slurry | product_acid, cake_to_wash | 673,086.2 | 673,086.2 | 0 | 0 | CLOSED |
| Countercurrent washing | 3 ideal stage(s); wash filtrate recycles to attack. | cake_to_wash, Wash water | wash_recycle, gypsum_cake | 802,078.2 | 802,078.2 | 1.1642e-10 | 1.4514e-14 | CLOSED |
| Overall plant boundary | External feeds vs product acid + final gypsum cake + off-gas. | Phosphate rock, Sulfuric acid (98 wt%), Wash water | product_acid, gypsum_cake, offgas | 725,878.8 | 725,878.8 | 3.4925e-10 | 4.8114e-14 | CLOSED |

Balances are reported as calculated; any inconsistency is shown as OPEN/FAIL in this table, the consistency checks and diagnostics, never silently forced to zero.

### 10.2 Water balance

| Item | kg/h |
|---|---|
| External water in feeds (incl. wash and acid moisture) | 350,124.1 |
| Reaction water net consumed (negative = produced) | 56,893.5 |
| Water in products (filter acid + final cake liquor + off-gas vapour) | 293,230.5 |
| Water balance error (out - (in - reaction consumed)) | 7.1182e-07 |
| Of which flash evaporation | 40,727.3 |

### 10.3 Component balances

Feed + calculated net reaction generation must equal product streams (filter acid + gypsum cake + off-gas).

| Component | Role | Feed (kmol/h) | Net generation (kmol/h) | Expected (kmol/h) | Products (kmol/h) | Residual (kmol/h) | Residual (%) | Status |
|---|---|---|---|---|---|---|---|---|
| fluorapatite | reactive | 311.27 | -308.16 | 3.11 | 3.11 | 0 | 0 | CLOSED |
| calcite | reactive | 261.40 | -261.40 | 0 | 0 | 0 | 0 | CLOSED |
| silica | reactive | 301.46 | -5.39 | 296.07 | 296.07 | 0 | 0 | CLOSED |
| h2so4 | reactive | 1,779.4 | -1,736.0 | 43.40 | 43.40 | -3.242775e-10 | -9.224727e-12 | CLOSED |
| water | reactive | 19,435.1 | -3,158.1 | 16,277.0 | 16,277.0 | 3.951391e-08 | 1.748924e-10 | CLOSED |
| h3po4 | reactive | 0 | 896.75 | 896.75 | 896.75 | -6.700361e-09 | -7.471822e-10 | CLOSED |
| gypsum | reactive | 0 | 1,736.0 | 1,736.0 | 1,736.0 | 0 | 0 | CLOSED |
| caf2 | reactive | 0 | 66.25 | 66.25 | 66.25 | 0 | 0 | CLOSED |
| hf | reactive | 0 | 154.08 | 154.08 | 154.08 | -1.151307e-09 | -7.472093e-10 | CLOSED |
| hf_gas | gas | 0 | 0 | 0 | 0 | 0 | 0 | CLOSED |
| sif4 | gas | 0 | 5.39 | 5.39 | 5.39 | 0 | 0 | CLOSED |
| co2 | gas | 0 | 261.40 | 261.40 | 261.40 | 0 | 0 | CLOSED |
| p2o5_cocryst | accounting | 0 | 13.87 | 13.87 | 13.87 | 0 | 0 | CLOSED |
| mgo | impurity | 0 | 0 | 0 | 0 | 0 | 0 | CLOSED |
| fe2o3 | impurity | 0 | 0 | 0 | 0 | 0 | 0 | CLOSED |
| al2o3 | impurity | 0 | 0 | 0 | 0 | 0 | 0 | CLOSED |
| cao | impurity | 0 | 0 | 0 | 0 | 0 | 0 | CLOSED |

### 10.4 Elemental balances

Elemental formula coverage: feed **100.00%** of mass, products **100.00%**. All stream mass is characterized by formulas, so the elemental balance below is a complete independent conservation check.

| Element | Feed (kmol atoms/h) | Products (kmol atoms/h) | Error (kmol atoms/h) | Error (%) | Status |
|---|---|---|---|---|---|
| Al | 0 | 0 | 0 | 0 | CLOSED |
| C | 261.40 | 261.40 | 0 | 0 | CLOSED |
| Ca | 1,817.8 | 1,817.8 | 0 | 0 | CLOSED |
| F | 311.27 | 311.27 | -1.151307e-09 | -3.698686e-10 | CLOSED |
| Fe | 0 | 0 | 0 | 0 | CLOSED |
| H | 42,429.0 | 42,429.0 | 5.712354e-08 | 1.346333e-10 | CLOSED |
| Mg | 0 | 0 | 0 | 0 | CLOSED |
| O | 31,675.0 | 31,675.0 | 1.141598e-08 | 3.604101e-11 | CLOSED |
| P | 933.82 | 933.82 | -6.700475e-09 | -7.175312e-10 | CLOSED |
| S | 1,779.4 | 1,779.4 | -3.242349e-10 | -1.822207e-11 | CLOSED |
| Si | 301.46 | 301.46 | 0 | 0 | CLOSED |

## 11. KPI summary and validation against the public reference

Comparison bands are explicit in `performance.py` (`KPI_SPECS`); a deviation is reported as DEVIATION, not hidden or tuned away. Reference notes state whether a target is published directly or derived from a published factor.

| KPI | Unit | Model | Reference | Delta | Band | Status | Reference note |
|---|---|---|---|---|---|---|---|
| Phosphate rock feed | t/d | 4,830.0 | 4,830.0 | 0 | 5.00 | PASS | 4,830 t/d; 78% fluorapatite / 13% calcite / 9% silica. |
| P2O5 in rock feed (calculated from minerals) | t/d | 1,590.6 | n/a | n/a | n/a | INFO | Guide quotes 33 wt% P2O5 (rounded); normative 78/13/9 mineral composition gives 32.93 wt%. |
| Sulfuric acid feed (98 wt%) | t/d | 4,273.6 | 4,285.7 | -12.12 | 128.57 | PASS | Derived 4,285.7 t/d from 2.80 t pure H2SO4/t P2O5 at 98 wt%; target 2.5% sulfate excess. |
| Pure H2SO4 feed (100% basis) | t/d | 4,188.1 | 4,200.0 | -11.89 | 126.00 | PASS | 2.80 t H2SO4/t P2O5 x 1,500 t/d. |
| Sulfate excess (actual, after CaF2 credit) | % | 2.50 | 2.50 | 0 | 0.05 | PASS | 2.5% above net stoichiometric demand. |
| P2O5 in filter acid | t/d | 1,497.2 | 1,500.0 | -2.78 | 30.00 | PASS | Guide states ~1,500 t/d P2O5. |
| Filter acid mass flow | t/d | 5,221.7 | 5,281.7 | -60.00 | 211.27 | PASS | Derived 1,500 / 0.284 = 5,281.7 t/d; feed temperatures/pressure unpublished. |
| Filter acid strength (P2O5 basis) | wt% | 28.67 | 28.40 | 0.27311 | 0.6 | PASS | Guide states 28.4 wt% P2O5 filter acid. |
| Filter acid as H3PO4 | wt% | 39.59 | 39.21 | 0.38048 | 0.8 | PASS | Equivalent 28.4 wt% P2O5 x (97.994/71.0) = 39.21 wt% H3PO4; not an independent guide number. |
| P2O5 recovery | % | 94.13 | 94.20 | -0.07 | 0.15 | PASS | Guide states 94.2%; displayed flows give 94.11% and the PAR loss formula gives 94.13%. |
| Unattacked P2O5 loss | % of feed | 1.00 | 1.00 | 3.7748e-15 | 0.05 | PASS | 1.0% of feed P2O5 (1 - attack efficiency). |
| Co-crystallized P2O5 loss | % of attacked | 3.00 | 3.00 | 0 | 0.05 | PASS | 3.0% of attacked P2O5 (2.97% of feed at X = 0.99). |
| Water-soluble P2O5 loss | % of feed | 1.90 | 1.90 | -5.5754e-11 | 0.02 | PASS | 1.9% of feed P2O5 left in washed cake liquor. |
| Dry gypsum factor | t/t P2O5 | 4.79 | 4.79 | 0.00076894 | 0.07 | PASS | 4.79 t dry gypsum per t P2O5 product. |
| Dry gypsum production (at model product rate) | t/d | 7,172.9 | 7,185.0 | -12.15 | 215.55 | PASS | Derived 4.79 x 1,500 = 7,185 t/d; the public figure is a rounded factor, not a daily rate. |
| Slurry solids at filtration | wt% | 48.34 | 48.00 | 0.33975 | 1.50 | PASS | Guide specifies 48 wt% slurry solids; not enforced, reported as a check. |
| Slurry holdup at 6 h residence | t | 4,038.5 | n/a | n/a | n/a | INFO | Computed from slurry mass flow x 6 h; guide states 6 h residence. |
| Flash water evaporation | t/d | 977.45 | 950.40 | 27.05 | 95.04 | PASS | Reference 11.0 kg/s = 950.4 t/d; derived from flash energy balance. |
| Flash cooling duty | MW | 26.26 | 25.60 | 0.65777 | 3.07 | PASS | Guide reports 25.6 MW flash cooling; calculated from latent heat and evaporation. |
| Reaction heat release | MW | 49.97 | 50.00 | -0.034595 | 1.50 | PASS | Guide reports 50.0 MW; formation-enthalpy network gives ~50.0 MW with SiO2/CaF2/CaCO3 reactions at 298 K. |
| Net heat after sensible heating, dilution and losses | MW | 26.26 | 26.80 | -0.54223 | 5.36 | PASS | Guide's 50.0 - 1.1 + 3.5 - 25.6 = 26.8 MW unexplained term; here it is explained by feed sensible heat. |
| Filter area (Ruth sizing) | m2 | 226.94 | 230.80 | -3.86 | 34.62 | PASS | Derived 1,500 / 6.5 = 230.8 m2; guide rounds to 230 m2. |
| Filtration P2O5 flux | t/(m2 d) | 6.60 | 6.50 | 0.097579 | 0.975 | PASS | Guide states ~6.5 t P2O5/(m2 d); Ruth parameters alpha, Rm, viscosity are inputs. |
| Final cake moisture (liquor mass fraction) | wt% | 28.57 | n/a | n/a | n/a | INFO | Model input cake liquor ratio 0.40 kg/kg dry solids gives 28.6 wt%; guide does not publish cake moisture. |

**Comparison tally:** 21 PASS, 0 DEVIATION, of 21 reference-backed KPIs.

### 11.1 Known reference inconsistencies and modelling explanations

- Stated recovery 94.2% vs displayed-flow 94.11% and PAR-equation 94.13%. Interpreting the 3.0% co-crystallized loss as a fraction of ATTACKED P2O5 gives losses of 1.00 + 2.97 + 1.90 = 5.87% and recovery 94.13%. Adding 3.0% on a feed basis would give 5.90% / 94.10%. The model preserves 94.13%; the gap to the stated 94.2% is 0.07 percentage points and is not forced closed.
- Guide's 50.0 MW attack heat is larger than the ~40.1 MW implied by -464 kJ/mol apatite at 86.47 mol/s. The model's formation-enthalpy network (R1-R5) gives ~50.0 MW, consistent with the guide's stated heat; the public heat breakdown is not internally reproducible without the undisclosed heat basis.
- The guide's 26.8 MW 'unexplained' heat term is largely explained here by sensible heating of cold feeds (mainly ~8,300 t/d wash water from 25 to 75 C); assumed feed temperatures are documented inputs.
- Rock feed is quoted as 33 wt% P2O5, but the normative 78/13/9 minerals give 32.93 wt% P2O5; the model derives P2O5 from the entered minerals/formulas rather than forcing 33%.
- The guide's gypsum factor is 4.79 t dry gypsum per t P2O5, which gives ~7,185 t/d at 1,500 t/d P2O5 (about 4,790 t/d would be a factor misread as a daily flow). The model reproduces the factor (4.7908 t/t) and scales daily gypsum with its calculated 1,497 t/d P2O5 product, giving 7,173 t/d.
- Unpublished inputs (feed temperatures, flash pressure consistency, cake liquor ratio, wash water flow in target mode, filtrate density/viscosity, heat-loss and dilution heats) are explicit assumptions; the 28.67 wt% vs 28.4 wt% filter acid strength is within the 0.6 pp comparison band and reflects them.

### 11.2 Internal consistency checks

| Check | Value | Limit | Unit | Status | Note |
|---|---|---|---|---|---|
| Overall mass balance error | 3.49246e-10 | 0.07258788 | kg/h | PASS | External feeds vs product acid + gypsum cake + off-gas. |
| Unit mass balance: Attack, digestion & flash cooler | 3.49246e-10 | 0.07258788 | kg/h | PASS | reactor_slurry, offgas |
| Unit mass balance: Filtration | 0 | 0.06730862 | kg/h | PASS | product_acid, cake_to_wash |
| Unit mass balance: Countercurrent washing | 1.164153e-10 | 0.08020782 | kg/h | PASS | wash_recycle, gypsum_cake |
| Max component-balance residual | 3.951391e-08 | 0.0001 | kmol/h | PASS | 0 component(s) outside numerical tolerance (limit 0.1 mol/h; relative ~1e-10 of plant flows). |
| Max elemental-balance residual | 5.712354e-08 | 0.0001 | kmol atoms/h | PASS | Only meaningful when all feed/product components have formulas; limit 0.1 mol atoms/h. |
| P2O5 accounting closure (product + losses - feed) | -4.755275e-07 | 0.06627463 | kg P2O5/h | PASS | Unattacked + co-crystallized + water-soluble + other cake P vs product acid. |
| Fluorine elemental closure | -1.151307e-09 | 0.0003112745 | kmol F/h | PASS | F feed = F in acid + final cake + off-gas. |
| Impurity / inert component closure | 0 | 0.0001 | kg/h | PASS | All non-reactive components are tracked to product acid, cake or off-gas. |
| Energy balance residual | 0 | 0.0001 | kW | PASS | Status: closed. |
| Wash flow targeting residual | -3.695072e-08 | 0.01 | kg P2O5/h | PASS | Brent solve on water-soluble P2O5 loss target. |
| Wash recycle fixed-point residual | 6.671842e-12 | 1e-07 | (-) | PASS | Scaled maximum recycle mole-flow residual. |
| Water balance error | 7.118215e-07 | 0.01 | kg/h | PASS | External water in - reaction water consumed vs water in products + flash vapour. |
| Ruth equation residual (t(v) - t_formation) | 0 | 1e-06 | s | PASS | Substituting the solved v back into the Ruth equation. |

## 12. Sensitivity analysis

One-at-a-time sweeps re-solve the entire flowsheet (including wash-flow targeting, recycle and flash balance) around the scenario. Infeasible points are skipped and marked in the CSV.

| Sweep | Value | Feasible | Recovery (%) | Filter acid (wt% P2O5) | H2SO4 (t/d) | Wash water (t/d) | Evap (t/d) | Dry gypsum (t/d) | Slurry solids (wt%) | Note |
|---|---|---|---|---|---|---|---|---|---|---|
| attack_efficiency | 0.97 | yes | 92.19 | 28.50 | 4,200.2 | 8,220.7 | 954.82 | 7,049.8 | 48.47 |  |
| attack_efficiency | 0.98 | yes | 93.16 | 28.59 | 4,236.9 | 8,269.1 | 966.14 | 7,111.3 | 48.40 |  |
| attack_efficiency | 0.985 | yes | 93.64 | 28.63 | 4,255.3 | 8,293.3 | 971.80 | 7,142.1 | 48.37 |  |
| attack_efficiency | 0.99 | yes | 94.13 | 28.67 | 4,273.6 | 8,317.5 | 977.45 | 7,172.9 | 48.34 |  |
| attack_efficiency | 0.995 | yes | 94.61 | 28.72 | 4,291.9 | 8,341.7 | 983.11 | 7,203.6 | 48.31 |  |
| attack_efficiency | 1.00 | yes | 95.10 | 28.76 | 4,310.3 | 8,365.9 | 988.77 | 7,234.4 | 48.28 |  |
| sulfate_excess | 0.01 | yes | 94.13 | 28.88 | 4,211.0 | 8,342.1 | 977.72 | 7,172.9 | 48.45 |  |
| sulfate_excess | 0.02 | yes | 94.13 | 28.74 | 4,252.7 | 8,325.7 | 977.54 | 7,172.9 | 48.38 |  |
| sulfate_excess | 0.025 | yes | 94.13 | 28.67 | 4,273.6 | 8,317.5 | 977.45 | 7,172.9 | 48.34 |  |
| sulfate_excess | 0.035 | yes | 94.13 | 28.53 | 4,315.3 | 8,301.2 | 977.27 | 7,172.9 | 48.26 |  |
| sulfate_excess | 0.05 | yes | 94.13 | 28.33 | 4,377.8 | 8,276.8 | 976.98 | 7,172.9 | 48.15 |  |
| sulfate_excess | 0.08 | yes | 94.13 | 27.92 | 4,502.9 | 8,228.3 | 976.37 | 7,172.9 | 47.92 |  |
| wash_stages | 1.00 | yes | 94.13 | 7.67 | 4,273.6 | 21,638.4 | 0 | 7,172.9 | 25.64 |  |
| wash_stages | 2.00 | yes | 94.13 | 17.42 | 4,273.6 | 11,412.5 | 698.76 | 7,172.9 | 39.99 |  |
| wash_stages | 3.00 | yes | 94.13 | 28.67 | 4,273.6 | 8,317.5 | 977.45 | 7,172.9 | 48.34 |  |
| wash_stages | 4.00 | yes | 94.13 | 40.94 | 4,273.6 | 6,881.9 | 1,106.7 | 7,172.9 | 53.52 |  |
| wash_stages | 5.00 | yes | 94.13 | 54.09 | 4,273.6 | 6,066.5 | 1,180.1 | 7,172.9 | 57.00 |  |
| wash_stages | 6.00 | no | n/a | n/a | n/a | n/a | n/a | n/a | n/a | ValidationError: Target water-soluble P2O5 loss (1.900% of feed) cannot be reached on the high-loss side of the feasible wash-flow window: even at the lowest feasible wash flow the computed loss is below the target (last feasible W=232675.0 kg/h, residual=-64.697 kg/h). Increase the target loss fraction, change the cake liquor ratio, or use fixed_wash_flow. Wash recycle cannot supply enough water/component inventory at this wash flow: water=-4.5e-07 kmol/h |
| cake_liquor_ratio | 0.3 | yes | 94.13 | 39.29 | 4,273.6 | 6,307.0 | 1,158.5 | 7,172.9 | 55.93 |  |
| cake_liquor_ratio | 0.35 | yes | 94.13 | 33.15 | 4,273.6 | 7,312.0 | 1,068.0 | 7,172.9 | 51.86 |  |
| cake_liquor_ratio | 0.4 | yes | 94.13 | 28.67 | 4,273.6 | 8,317.5 | 977.45 | 7,172.9 | 48.34 |  |
| cake_liquor_ratio | 0.45 | yes | 94.13 | 25.26 | 4,273.6 | 9,323.2 | 886.89 | 7,172.9 | 45.27 |  |
| cake_liquor_ratio | 0.5 | yes | 94.13 | 22.57 | 4,273.6 | 10,329.2 | 796.31 | 7,172.9 | 42.56 |  |
| temperature | 60.00 | yes | 94.13 | 29.58 | 4,273.6 | 8,422.5 | 1,242.7 | 7,172.9 | 48.82 |  |
| temperature | 65.00 | yes | 94.13 | 29.27 | 4,273.6 | 8,387.4 | 1,154.6 | 7,172.9 | 48.66 |  |
| temperature | 70.00 | yes | 94.13 | 28.97 | 4,273.6 | 8,352.3 | 1,066.2 | 7,172.9 | 48.50 |  |
| temperature | 75.00 | yes | 94.13 | 28.67 | 4,273.6 | 8,317.5 | 977.45 | 7,172.9 | 48.34 |  |
| temperature | 80.00 | yes | 94.13 | 28.38 | 4,273.6 | 8,282.9 | 888.64 | 7,172.9 | 48.18 |  |

![Sensitivity analysis](figures/sensitivity.png)

![Energy breakdown](figures/energy_breakdown.png)

## 13. Assumptions and limitations

- **Reaction network:** R1-R5 are a simplified, atom-balanced description of the dihydrate route. Calcite first-call on acid in fixed-feed mode and full calcite conversion input are assumptions. Real rock impurities (Mg, Al, Fe, Na, K, U, Cd, etc.) are tracked as inert bookkeeping species unless the user defines them; no impurity acid consumption, co-crystallization, activity or solubility is modelled.
- **Fluorine chemistry:** the 7/43/50% gas/cake/acid fluorine split and SiF4 fraction are user inputs, not universal coefficients. R3 consumes reactive SiO2 only up to availability; shortfall becomes HF(g). No fluoride speciation (H2SiF6, Na/K fluosilicates) or off-gas scrubbing is modelled.
- **Thermochemistry:** formation enthalpies at 298.15 K with lumped solution/dilution heats; no temperature dependence of reaction enthalpies or heat capacities (feed cp are constants); no heat of crystallization. Heat losses default to zero; real losses must be supplied.
- **Flash model:** water-only vapour-liquid equilibrium (Antoine saturation pressure, steam-table latent heat). The liquid is treated as water for VLE, so acid concentration and electrolyte effects on water activity/boiling point are not predicted. In temperature mode the specified pressure is only checked for consistency; in pressure mode the flash temperature is the water saturation temperature at that pressure.
- **Wash model:** ideal stages with equal compositions on both outlets; stage efficiency below 1 is an interpolation shortcut. The wash-balance closure with recycle requires a positive cake liquor retention r. Non-ideal hydraulics, liquor viscosity changes, gypsum solubility and redissolution/precipitation are ignored.
- **Filtration:** Ruth constant-pressure sizing with user-supplied alpha, Rm, viscosity and assumed filtrate density; cake retention r is independent of Ruth sizing. Wash/dry sector hydraulics, cloth resistance, compressibility and crystal-size effects are not modelled.
- **Unpublished reference inputs:** feed temperatures (25 C assumed), cake liquor ratio r = 0.40 kg/kg (calibration assumption), target-mode wash flow (solved; the entered 8,000 t/d is only a scaling value), filtrate density 1,320 kg/m3 and viscosity 3.95 mPa.s, heat-loss 0 kW, and lumped solution/dilution heats. In the reference scenario these documented assumptions give 28.67 wt% P2O5 filter acid (guide 28.4 wt%) and 977 t/d evaporation (guide 950 t/d), both within the stated comparison bands; they are not universal plant constants.
- **Residence time:** 6 h is used only to compute slurry holdup; conversion is an input, so the model does not predict residence-time-dependent conversion or crystal size distribution.
- **Reference interpretation:** 3.0% co-crystallized loss is treated as a fraction of attacked P2O5, matching the PAR recovery equation and the displayed 94.13% recovery; on a feed basis it is 2.97%. The stated 94.2% is not reachable with the displayed losses and is preserved as a 0.07 pp discrepancy.

## 14. Diagnostics and convergence

| Level | Source | Message |
|---|---|---|
| info | filtration | Specific cake resistance alpha and medium resistance Rm are user inputs, not predictions from crystal size. |
| info | filtration | c_s is dry solids per volume of bulk filtrate (the filtrate flow used for product acid). |
| info | filtration | Area from solids balance = 226.94 m2; area from filtrate volume = 226.94 m2; mean reported. |

| Convergence / closure item | Value |
|---|---|
| wash_flow_kg_h | 346,562.7 |
| wash_scale_factor | 1.04 |
| acid_scale_factor | 0.9971698 |
| feed_wash_flow_entered_kg_h | 333,333.3 |
| target_soluble_loss_residual_kg_h | -3.695072e-08 |
| inner_recycle_scaled_residual | 6.671842e-12 |
| energy_balance_status | closed |
| energy_balance_error_kw | 0 |
| overall_mass_balance_error_kg_h | 3.49246e-10 |
| water_feed_external_kg_h | 350,124.1 |
| water_reaction_consumed_kg_h | 56,893.5 |
| water_product_kg_h | 293,230.5 |
| water_evaporated_kg_h | 40,727.3 |
| water_balance_error_kg_h | 7.118215e-07 |

## 15. Reproducibility and files

- Reference case: `python -m wet_process_simulator.main run-reference --outdir outputs/reference`
- Any scenario: `python -m wet_process_simulator.main run --scenario my_scenario.json --outdir outputs/my_case`
- Interactive GUI: `streamlit run app.py` (dynamic feed entry, custom components, operating inputs, exports).
- Tests: `python -m pytest -q`.

Files written to this output directory:

- `engineering_report.md` (this report), `workbook.xlsx` (all tables), `streams.csv`, `kpis.csv`, `validation_reference.csv`, `consistency_checks.csv`, `sensitivity.csv`, and the full set in `csv/`.
- Figures: `pfd.png`, `pfd.svg`, `energy_breakdown.png`, `losses.png`, `sensitivity.png` (when enabled).
- `scenario.json` (fully reproducible input deck) and `summary.json` (machine-readable results).

---
*Generated by `wet_process_simulator` - all values are outputs of the model equations applied to the scenario inputs above.*
