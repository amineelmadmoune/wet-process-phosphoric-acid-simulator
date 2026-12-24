# Data Provenance

This file lists where every number used by the simulator comes from and separates **published reference data**, **physical/thermodynamic data**, and **explicit modelling assumptions**. The public reference guide is:

> MaximaLabs, *Wet-process phosphoric acid: dihydrate reactor-filter, 1500 t/d P2O5*, <https://maximalabs.io/guides/wet-process-phosphoric-acid-dihydrate>.

The reference is an illustrative computational benchmark, not a plant data set.

## 1. Atomic weights and molecular weights

`wet_process_simulator/components.py` contains an abridged IUPAC conventional atomic-weight table (H 1.008, C 12.011, N 14.007, O 15.999, F 18.998403163, Na 22.98976928, Mg 24.305, Al 26.9815385, Si 28.085, P 30.973761998, S 32.06, Cl 35.45, K 39.0983, Ca 40.078, Fe 55.845, ...). Built-in **molecular weights are always recomputed from the formula** with this table, even when a rounded literature value is shown in the component record. Elemental balances use the same table, so mass and element closure are not masked by inconsistent rounded MWs.

Examples (kg/kmol): H2O 18.015, H2SO4 98.072, H3PO4 97.994, CaSO4·2H2O 172.164, Ca5(PO4)3F 504.298, CaCO3 100.086, SiO2 60.083, P2O5 141.939, HF 20.006, SiF4 104.076, CO2 44.009, CaF2 78.074.

The P2O5/H3PO4 conversion factor is `2 × 97.994 / 141.943 = 1.3808` in mass terms (using the formula-derived MWs, 1.38075). Hence 28.4 wt% P2O5 corresponds to 39.2 wt% H3PO4. H3PO4 and P2O5 are never interchanged in the outputs.

## 2. Built-in components and standard formation enthalpies (298.15 K, kJ/mol)

| Key | Formula | Phase | Role | ΔHf,298 | Provenance |
|---|---|---|---|---:|---|
| fluorapatite | Ca5(PO4)3F | solid | reactive | −6872.0 | Robie & Hemingway (1995), USGS Bulletin 2131; Ca10 value −13,744 kJ/mol halved per Ca5 unit |
| calcite | CaCO3 | solid | reactive | −1207.6 | NIST/CRC standard value |
| silica | SiO2 | solid | reactive | −910.7 | NIST/CRC quartz value |
| h2so4 | H2SO4 | liquid | reactive | −814.0 | NIST/CRC pure liquid |
| water | H2O | liquid | reactive | −285.83 | NIST/CRC liquid |
| h3po4 | H3PO4 | liquid | reactive | −1288.3 | NBS 1982 aqueous standard (used for product acid in solution) |
| gypsum | CaSO4·2H2O | solid | reactive | −2022.6 | NIST/CRC |
| caf2 | CaF2 | solid | reactive | −1219.6 | NIST/CRC |
| hf | HF | liquid | reactive | −332.63 | NBS 1982 HF(aq) |
| hf_gas | HF | gas | gas | −273.3 | NIST/CRC gas |
| sif4 | SiF4 | gas | gas | −1615.0 | NIST/CRC gas |
| co2 | CO2 | gas | gas | −393.51 | NIST/CRC gas |
| p2o5_cocryst | P2O5 | solid | accounting | −1719.11 | **Accounting convention**: `2×(−1288.3) − 3×(−285.83)` so R5 has zero enthalpy; not a solid-phase thermodynamic model |
| mgo | MgO | solid | impurity | −601.6 | Reference only; no impurity reaction |
| fe2o3 | Fe2O3 | solid | impurity | −824.2 | Reference only; no impurity reaction |
| al2o3 | Al2O3 | solid | impurity | −1675.7 | Reference only; no impurity reaction |
| cao | CaO | solid | impurity | −635.1 | Reference only; no impurity reaction |

These are standard textbook/thermochemical data at 298.15 K; they have not been re-derived from primary literature for this project. Where NIST and NBS values differ slightly (e.g. aqueous vs liquid H3PO4), the table above is the model's consistent set. Reaction enthalpies derived from the table:

| Reaction | ΔHr,298 (kJ per mol extent) | Heat at reference extents (MW) |
|---|---:|---:|
| R1 fluorapatite attack | −510.23 | 43.68 |
| R2 calcite attack | −108.68 | 7.89 |
| R3 silica fluorination | +54.56 (endothermic) | −0.08 |
| R4 CaF2 formation | +82.60 (endothermic) | −1.52 |
| R5 P2O5 accounting | 0.00 | 0.00 |
| **Total** | | **49.97** |

## 3. Reference values from the MaximaLabs guide (benchmark targets)

| Quantity | Reference value | Usage in model |
|---|---|---|
| Phosphate rock feed | 4,830 t/d | reference scenario feed |
| Rock composition | 78 wt% fluorapatite, 13 wt% calcite, 9 wt% silica | reference scenario feed |
| Rock P2O5 | ~33 wt% (rounded) | compared; model derives 32.93 wt% from minerals |
| Sulfuric acid | 98 wt% H2SO4; 2.5% sulfate excess | reference scenario, target acid-sizing mode |
| Reactor temperature | 75 °C | reference scenario |
| Residence time | 6 h | slurry holdup only; not a conversion model |
| Slurry solids | 48 wt% | comparison KPI, not enforced |
| Wash stages | 3 | reference scenario |
| Product P2O5 | ~1,500 t/d | comparison KPI |
| Filter acid strength | 28.4 wt% P2O5 | comparison KPI (model 28.67 wt%) |
| P2O5 recovery | stated 94.2%; displayed flows ~94.11% | comparison KPI; model 94.13% |
| P losses | 1.0% unattacked, 3.0% co-crystallized, 1.9% water-soluble | reference scenario; 3.0% interpreted on attacked P2O5 |
| Gypsum factor | 4.79 t dry gypsum / t P2O5 | comparison KPI; daily 7,185 t/d at 1,500 t/d P2O5 |
| Filter area | 230 m² (derived 230.8 m²) | comparison KPI |
| P2O5 flux | ~6.5 t P2O5/(m²·d) | comparison KPI |
| Attack heat | 50.0 MW | comparison KPI (model 49.97 MW from R1–R5) |
| H3PO4 solution heat | +3.5 MW | lumped value 143 kJ/kg H3PO4 reproduces magnitude |
| H2SO4 dilution heat | −1.1 MW | lumped value −22.7 kJ/kg pure H2SO4 reproduces magnitude |
| Flash cooling | 25.6 MW | comparison KPI (model 26.26 MW) |
| Flash evaporation | 11.0 kg/s = 950.4 t/d | comparison KPI (model 977.45 t/d) |
| "Unexplained" heat | 26.8 MW | explained here by sensible heating of cold feeds (model 26.10 MW) |
| Filter parameters | α = 1.44×10⁸ m/kg, Rm = 1.0×10⁹ 1/m, ΔP = 49,102.7 Pa, cycle 180 s, formation 0.10, wash 0.45, dry 0.45, viscosity 3.95×10⁻³ Pa·s | Ruth sizing inputs (viscosity is an input; the guide's use is as documented in prior extraction) |

Reference numbers were taken from the public guide and the Stage 2 extraction documents in the workspace (`WPPA_Stage2_Preparation/`), which remain read-only inputs. The guide's own arithmetic inconsistencies (e.g. 26.8 MW, 94.2% vs 94.11%) are listed in `validation.reference_summary` and Section 11 of the generated report.

## 4. Steam/water property correlations

- **Antoine equation** for water, NIST: `log10(P/mmHg) = 8.07131 − 1730.63/(233.426 + T/°C)`, valid about 1–100 °C. At 75 °C this gives 0.3855 bar, matching the reference flash pressure 0.385 bar to 0.13%.
- **Latent heat table**: 2500.9 (0 °C), 2441.7 (25 °C), 2382.0 (50 °C), 2321.0 (75 °C), 2256.9 (100 °C) kJ/kg, linearly interpolated; outside 0–100 °C a Watson correlation anchored at the normal boiling point (2256.9 kJ/kg at 373.15 K, critical temperature 647.096 K, exponent 0.38) is used. These are fresh-water steam-table values; no electrolyte correction is applied.

## 5. Explicitly assumed inputs (not published in the guide)

| Assumption | Value | Rationale / sensitivity |
|---|---|---|
| Feed temperatures | rock 25 °C, acid 25 °C, wash water 25 °C | not published; dominates the 26 MW sensible term, especially wash water (20.12 MW). Feed temperature is a user input. |
| Feed pressures | 1.01325 bar | atmospheric; only stored for stream reporting, not used in VLE |
| Feed heat capacities | rock 0.90, acid 1.40, water 4.18 kJ/(kg·K) | typical values; user inputs |
| Cake liquor ratio r | 0.40 kg liquor/kg dry solids | calibrated assumption; controls wash water needed, product acid strength and cake moisture |
| Filtrate density | 1,320 kg/m³ | assumed for Ruth sizing; user input |
| Filtrate viscosity | 3.95×10⁻³ Pa·s | assumed/guide-derived input; user input |
| Wash mode reference flow | 8,000 t/d entered; solved 8,317.5 t/d | entered flow is only a scale in `target_soluble_loss` mode |
| Heat loss | 0 kW | no published value; user input |
| Extra heat input | 0 kW | no published value |
| Slurry cp | 2.8 kJ/(kg·K) | only relevant when `T_reactor > T_flash`; user input |
| H3PO4 solution heat | +143 kJ/kg H3PO4 | lumped to give ~3.5 MW for 86.1 t/h H3PO4 product; user input |
| H2SO4 dilution heat | −22.7 kJ/kg pure H2SO4 | lumped to give ~−1.1 MW for 174.5 t/h H2SO4 fed; user input |
| Fluorine split | 7% gas / 43% cake / 50% acid of F released by attacked apatite | reference/default split; user inputs, not universal coefficients |
| SiF4 share of gas F | 100% when reactive silica suffices | default; shortfall becomes HF(g) |
| Co-crystallized loss basis | 3.0% of attacked P2O5 | matches PAR recovery equation (94.13%); user input |
| Calcite conversion | 100% | default; user input |
| Attack efficiency | 99% | reference default; user input |
| Slurry density for holdup volume | not set | optional user input; holdup is reported in tonnes |

## 6. Software and numerical tolerances

- Python 3.15.3; NumPy, SciPy (`brentq`, `least_squares`), Pandas, Matplotlib, openpyxl, Streamlit, pytest.
- Recycle fixed point: damped iteration, convergence threshold scaled residual < 1e-11 (or least-squares fallback with residual check; failure raises `InfeasibleState` rather than returning an unconverged answer).
- Outer wash-flow target: Brent's method, `xtol = max(1e-3 kg/h, 1e-8 × entered wash flow)`, `rtol = 1e-10`.
- Consistency-check limits: mass balance ≤ max(1e-3 kg/h, 1e-7 × flow); component/element residuals ≤ 1e-4 kmol/h (0.1 mol/h on thousands of kmol/h); P2O5 closure ≤ max(1e-3, 1e-6 × feed) kg/h; energy residual ≤ 1e-4 kW; wash target residual ≤ 0.01 kg P2O5/h; Ruth equation residual ≤ 1e-6 s; water balance ≤ 1e-2 kg/h.
