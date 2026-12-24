# Wet-Process Phosphoric Acid (Dihydrate Route) Simulator

A modular, interactive Python simulator for a wet-process phosphoric acid (WPPA) train using the **dihydrate (DH) route**: conversion-based attack/digestion reactor, flash cooler/evaporator, constant-pressure gypsum filtration, true N-stage countercurrent washing with internal wash-filtrate recycle, P2O5 loss accounting, mass/component/elemental balances, KPIs and validation against the public MaximaLabs reference case.

Every flow, duty, area and KPI is calculated from the model equations and the scenario inputs. Nothing in the results is hard-coded, and reference deviations are reported rather than tuned away. The reference case is an **illustrative external benchmark**, not plant data.

- Reference guide: <https://maximalabs.io/guides/wet-process-phosphoric-acid-dihydrate>
- Route scope: **dihydrate only** (attack/digestion, flash cooler, filtration, gypsum washing). No hemihydrate, anhydrite, concentration or purification unit is modelled.
- Internal basis: **kmol/h and kg/h**; results are also shown in **t/d** (24 h/d, 1,000 kg/t).
- Phosphorus is tracked on a **P2O5-equivalent** basis; H3PO4 mass and P2O5 mass are always distinguished
  (`m_H3PO4 = m_P2O5 × 2·MW(H3PO4)/MW(P2O5) ≈ 1.3808 × m_P2O5`).

## 1. Installation

From the project directory (`wet_process_simulator/`):

```powershell
python -m pip install -r requirements.txt
```

Python 3.11+ is recommended (developed and tested on Python 3.15.3). The CLI, solver, reporting and tests need only NumPy, SciPy, Pandas, Matplotlib, openpyxl and pytest. Streamlit is required only for the GUI.

## 2. Quick start (CLI)

```powershell
# Solve the built-in MaximaLabs reference case and write all deliverables
python -m wet_process_simulator.main run-reference --outdir outputs/reference

# Faster run without sensitivity sweeps / plots
python -m wet_process_simulator.main run-reference --outdir outputs/reference --no-sensitivity --no-plots

# Write an editable scenario JSON, modify it, validate it, then run it
python -m wet_process_simulator.main init-scenario my_case.json
python -m wet_process_simulator.main validate --scenario my_case.json
python -m wet_process_simulator.main run --scenario my_case.json --outdir outputs/my_case

# Resize only the rock feed of the reference case (t/d)
python -m wet_process_simulator.main run-reference --rock-t-d 6000 --outdir outputs/rock6000 --no-sensitivity
```

The reference run takes about 0.15 s for the solve and about 7 s including sensitivity sweeps, figures, Excel and the report.

### Reference-case result (calculated by the model)

| Item | Model | Public reference |
|---|---:|---:|
| Phosphate rock feed | 4,830.0 t/d | 4,830 t/d |
| Rock composition | 78 / 13 / 9 wt% fluorapatite / calcite / silica | same |
| P2O5 in rock (from minerals) | 1,590.59 t/d (32.93 wt%) | ~33 wt% (rounded) |
| H2SO4 98 wt% feed | 4,273.58 t/d (4,188.11 t/d pure; excess 2.50%) | ~4,285.7 t/d derived / ~4,200 t/d pure |
| P2O5 in filter acid | 1,497.22 t/d | ~1,500 t/d |
| Filter acid flow / strength | 5,221.70 t/d at 28.673 wt% P2O5 (39.590 wt% H3PO4) | 28.4 wt% P2O5 |
| P2O5 recovery | 94.130% | stated 94.2%, displayed ~94.11% |
| Losses: unattacked / co-cryst. / water-soluble | 1.000% / 3.000% of attacked (2.970% of feed) / 1.900% of feed | 1.0 / 3.0 / 1.9% |
| Dry gypsum | 7,172.85 t/d (4.7908 t dry gypsum/t P2O5) | 4.79 t/t P2O5 (~7,185 t/d at 1,500 t/d) |
| Final wet cake | 10,932.37 t/d (28.57 wt% liquor) | not published |
| Slurry solids at filtration | 48.34 wt% | 48 wt% |
| Wash water solved for 1.9% soluble loss | 8,317.51 t/d | not published (only 3 stages) |
| Flash evaporation | 977.45 t/d (11.31 kg/s) at 26.258 MW | 950.4 t/d (11.0 kg/s) at 25.6 MW |
| Reaction heat at 298.15 K | 49.965 MW | 50.0 MW |
| Sensible heating of cold feeds | 26.098 MW (wash water 20.12 MW) | listed as 26.8 MW "unexplained" |
| Ruth filter area / P2O5 flux | 226.94 m² / 6.598 t P2O5/(m²·d) | ~230.8 m² / ~6.5 t/(m²·d) |
| Overall mass-balance error | ~1e-10 kg/h | — |
| P2O5 conservation residual | ~1e-7 kg P2O5/h | — |
| Internal consistency checks | 14/14 PASS | — |
| Reference-backed KPIs within explicit bands | 21/21 PASS | — |

See `outputs/reference/engineering_report.md` for the full report, tables, figures and assumptions.

## 3. Streamlit GUI

```powershell
streamlit run app.py
```

The GUI has three tabs:

1. **Feeds & components** – add/remove feeds dynamically (name, total kg/h, wt% composition that must sum to 100%, temperature, pressure, phase, cp); add arbitrary custom components (key, name, formula and/or MW, phase, non-reactive role); set optional impurity/dissolved-species splits to product acid.
2. **Conditions & equipment** – operating conditions (temperatures, flash pressure/mode, conversions, F split, acid-sizing and wash modes, stages, cake liquor ratio), flash energy inputs and Ruth filter parameters.
3. **Results** – headline KPIs, downloads (report `.md`, Excel workbook, KPIs CSV, scenario JSON), PFD and stream table, KPIs + reference validation + consistency checks, reaction tables, mass/component/elemental balances, energy/filter/wash tables, losses/distributions and diagnostics.

The GUI calls the same `solve_flowsheet` and `generate_outputs` functions as the CLI and writes to `outputs/gui_run/`.

## 4. Dynamic feeds, custom components and scenario JSON

A scenario is a plain JSON file (`init-scenario` writes a complete example). Key points:

- **Feeds:** each feed has `name`, `kind` (`rock`, `sulfuric_acid`, `wash_water`), `total_kg_per_h`, `temperature_c`, `pressure_bar`, `phase`, `cp_kj_kg_k`, `enabled`, and a list of `components` with `wt_percent` (sum must be 100 ± 0.01 wt%) and optional `liquid_fraction`.
- **Required feeds:** at least one enabled feed of each kind. Rock must contain fluorapatite in target-excess mode; acid must contain H2SO4; wash water is liquid and may contain water plus neutral dissolved species (no solids, acids or P-bearing species in the base architecture).
- **Built-in components:** fluorapatite, calcite, silica, H2SO4, water, H3PO4, gypsum, CaF2, HF(aq), HF(g), SiF4, CO2, P2O5 (accounting), MgO, Fe2O3, Al2O3, CaO.
- **Custom components:** define `key`, `name`, optional `formula`, optional `mw`, `phase` and `role` in `inert_solid`, `impurity`, `dissolved` or `gas`. A custom component **cannot be reactive**. If a formula is supplied, MW is checked against the formula weight (within 1%) and used for elemental balances; formula-less custom components are tracked by MW only and flagged as incomplete elemental coverage. Custom components default to the cake if solid and to the liquid if dissolved; override with `impurity_distribution` (fraction to product acid) or a per-feed `liquid_fraction`.
- **Acid sizing:** `target_sulfate_excess` rescales the acid-kind feeds (preserving their H2SO4/water ratio) so total H2SO4 equals net stoichiometric demand × (1 + excess). `fixed_feed` uses the entered acid flow; calcite has first call on acid and H2SO4 may limit fluorapatite conversion.
- **Wash sizing:** `target_soluble_loss` solves the wash-water flow for the target water-soluble P2O5 loss (the entered wash flow is only a scale). `fixed_wash_flow` uses the entered flow and reports the resulting loss; an infeasible water balance raises a clear validation error. In the sensitivity sweep, N = 1–5 stages are feasible at the 1.9% target; N = 6 is marked infeasible because even at the lowest feasible wash flow the predicted soluble loss is already below 1.9% (the reported error explains this).

## 5. Package layout

```text
wet_process_simulator/
├── app.py                       # Streamlit GUI
├── requirements.txt
├── README.md
├── docs/
│   ├── DATA_PROVENANCE.md
│   ├── MODEL_EQUATIONS.md
│   └── ASSUMPTIONS_AND_LIMITATIONS.md
├── tests/
│   ├── conftest.py
│   ├── test_components.py
│   ├── test_reactions.py
│   ├── test_washing.py
│   ├── test_energy_and_filtration.py
│   └── test_flowsheet.py
├── outputs/reference/           # generated by run-reference (report, Excel, CSV, figures)
└── wet_process_simulator/
    ├── __init__.py
    ├── __main__.py
    ├── components.py            # formula parser, atomic weights, built-ins, custom components, MW, ΔHf
    ├── inputs.py                # dataclasses, validation, JSON, reference scenario
    ├── streams.py               # stream object and helpers
    ├── reactions.py             # R1–R5, extents, acid sizing, F split, reaction heat
    ├── reactor.py               # reactor wrapper and reaction/conversion/product tables
    ├── energy_balance.py        # Antoine Psat, latent heat, sensible/dilution terms, flash solve
    ├── filtration.py            # Ruth constant-pressure sizing and flux
    ├── washing.py               # ideal N-stage countercurrent wash solver
    ├── losses.py                # independent P2O5 loss accounting and closure residual
    ├── mass_balance.py          # unit/overall/component/elemental balances
    ├── flowsheet.py             # coupled recycle + wash + energy solver (SimulationResult)
    ├── performance.py           # KPI definitions, reference targets/bands, headline KPIs
    ├── validation.py            # reference comparison and internal consistency checks
    ├── reporting.py             # CSV/Excel/Markdown report generation
    ├── plots.py                 # DH-only PFD, energy/loss plots, sensitivity sweeps
    └── main.py                  # CLI
```

Module-level documentation of equations and data is in `docs/`.

## 6. Outputs

`run-reference` (or `run`) writes to `--outdir`:

- `engineering_report.md` – complete engineering report: executive summary, inputs, reactions, flowsheet and streams, energy balance, filtration, washing, distributions, balances, KPI validation, sensitivity, assumptions/limitations, diagnostics, reproducibility.
- `workbook.xlsx` – all tables in one Excel workbook (plus `Sensitivity` when enabled).
- `csv/*.csv` – every table as CSV; convenience copies at the top level (`kpis.csv`, `validation_reference.csv`, `consistency_checks.csv`, `streams.csv`, `component_balance.csv`, `element_balance.csv`).
- `figures/pfd.png`, `figures/pfd.svg`, `figures/energy_breakdown.png`, `figures/losses.png`, `figures/sensitivity.png`.
- `scenario.json` – full input deck for reproducibility.
- `summary.json` – machine-readable performance, losses, validation, diagnostics, convergence.
- `sensitivity.csv` – one-at-a-time sweeps around the scenario (infeasible points are kept and marked).

## 7. Tests

```powershell
python -m pytest -q
```

The suite (40 tests) covers:

- formula parsing, MW derivation from formulas, built-in/custom component validation and non-reactivity of custom components;
- atom balance of R1–R5, reaction enthalpies, conversions, limiting reactant, acid target/fixed-feed limitation, silica shortfall → HF(g), CaF2 diversion, fluorine closure;
- ideal N-stage countercurrent stage equations, closed-form remaining fraction, contrast with independent dilution, stage-efficiency shortcut, wash with solute in wash water and zero wash;
- water vapour pressure/latent heat correlations, energy balance response and residuals, pressure/temperature modes;
- Ruth equation residual and sizing identity, parameter sensitivity;
- end-to-end reference performance, losses and the 94.13% vs 94.2% gap, mass/component/elemental closure, P2O5 vs H3PO4 basis, F distribution, energy, wash coupling/recycle, filter sizing;
- scenario variants: fixed wash flow, 2/3/4 wash stages, cake liquor ratio, temperature, pressure mode, fixed acid feed with H2SO4 limitation, invalid inputs.

## 8. Reference discrepancies and documented limitations (summary)

These are kept visible by the model and discussed in detail in the report and docs:

- **Recovery 94.2% vs 94.13%.** Interpreting the 3.0% co-crystallized loss as a fraction of *attacked* P2O5 gives losses 1.00 + 2.97 + 1.90 = 5.87% and recovery 94.13%. A feed-basis 3.0% would give 5.90% / 94.10%. The stated 94.2% (and displayed ~94.11%) cannot all hold simultaneously; the 0.07 pp gap is preserved.
- **Rock P2O5 33 wt% vs 32.93 wt%.** 78/13/9 wt% fluorapatite/calcite/silica contains 32.93 wt% P2O5; the model derives P2O5 from formulas instead of forcing 33%. At 4,830 t/d rock this is 1,590.6 t/d P2O5 feed, so product P2O5 is 1,497.2 t/d at 94.13% recovery (the guide rounds to ~1,500 t/d).
- **Gypsum factor.** 4.79 t dry gypsum/t P2O5 is a factor, giving ~7,185 t/d at 1,500 t/d P2O5; the model reproduces 4.7908 t/t and 7,172.9 t/d at its calculated product rate.
- **Heat balance.** The public 50.0 MW attack heat is not reproducible from −464 kJ/mol apatite at 86.47 mol/s (~40.1 MW); the atom-balanced R1–R5 network with standard formation enthalpies gives 49.97 MW. The 26.8 MW "unexplained" term is largely cold-feed sensible heating (26.10 MW here, 20.12 MW of it wash water heated 25 → 75 °C), but feed temperatures are not published and are explicit assumptions.
- **Unpublished inputs.** Feed temperatures (25 °C assumed), cake liquor ratio r = 0.40 kg/kg dry solids (calibration assumption), target-mode wash flow (solved; the entered 8,000 t/d is only a scale), filtrate density 1,320 kg/m³ and viscosity 3.95 mPa·s, zero heat loss, and lumped solution/dilution heats (H3PO4 +143 kJ/kg, H2SO4 −22.7 kJ/kg) are documented user inputs, not universal constants. They explain the 28.67 wt% vs 28.4 wt% filter acid and 977 vs 950 t/d evaporation, both within the stated bands.
- **Model simplifications.** Conversion-based reactor (no invented kinetics; 6 h residence only sizes holdup), water-only flash VLE (Antoine + steam-table latent heat), ideal wash stages (stage efficiency below 1 uses an N_eff = ηN interpolation shortcut), Ruth filtration with empirical retention independent of Ruth sizing, F splits (7/43/50%) and impurity splits as user inputs, no impurity acid consumption or co-crystallization, no gypsum solubility/redissolution, no fluoride speciation or off-gas scrubbing.

## 9. Documentation

- [`docs/MODEL_EQUATIONS.md`](docs/MODEL_EQUATIONS.md) – equations for reactions, acid sizing, losses, flash energy, Ruth filtration, countercurrent washing and balances.
- [`docs/DATA_PROVENANCE.md`](docs/DATA_PROVENANCE.md) – source and values of atomic weights, MWs, formation enthalpies, reference targets and assumed inputs.
- [`docs/ASSUMPTIONS_AND_LIMITATIONS.md`](docs/ASSUMPTIONS_AND_LIMITATIONS.md) – full assumption register and limitations, including what would be needed for a plant-grade model.


Collaboration and Future Development

Contributions, technical feedback, and scientific collaboration are welcome.

Areas of potential development include:

Advanced thermodynamic and electrolyte models.

More detailed reaction and crystallization kinetics.

Improved gypsum filtration and washing models.

Process optimization and sensitivity analysis.

Industrial data integration and model validation.

Integration with process simulation and scientific computing tools.

Chemical engineers, process engineers, researchers, and Python developers interested in process modelling and optimization are particularly welcome.

Feel free to contribute through GitHub Issues, Discussions, or Pull Requests.

Author

Mohamed Amine EL MADMOUNE

Chemical Engineering | Analytical Sciences | Chemometrics | Process Modelling | Data Science

Interested in the intersection of chemical engineering, scientific computing, machine learning, and industrial process optimization.

Connect with me:

LinkedIn – Mohamed Amine EL MADMOUNE

GitHub – aminezs77

Building transparent, reproducible, and collaborative tools for chemical process engineering.
