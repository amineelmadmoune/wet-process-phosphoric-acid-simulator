# Model Equations

All internal flows are kmol/h and kg/h; `t/d = kg/h × 24 / 1000`. Component `k` has molar mass `MW_k` (kg/kmol) and mole flow `n_k` (kmol/h), so mass flow is `m_k = n_k MW_k`.

## 1. Notation and elemental basis

- `n_ap, n_cal, n_sil`: fluorapatite, calcite and silica fed (kmol/h).
- `X`: fluorapatite attack efficiency (user input); `X_c`: calcite conversion.
- `c`: co-crystallized P2O5 fraction of attacked P2O5.
- `f_g, f_c, f_a`: fractions of fluorine released by R1 sent to gas, cake and acid liquor (`f_g + f_c + f_a = 1`); defaults 0.07 / 0.43 / 0.50.
- `s`: SiF4 fraction of gas-destined fluorine (`sif4_fraction_of_gas_fluorine`).
- `e`: target sulfate excess fraction (default 0.025).
- `MW_P2O5` is the formula weight of P2O5 (2 P + 5 O = 141.939 kg/kmol).

Every component has an elemental composition from its formula; each reaction's stoichiometric vector `ν` is checked so that `Σ_k ν_k · atoms(k, el) = 0` for every element (tests enforce machine-zero residuals).

## 2. Reaction network (conversion-based)

| ID | Reaction | Extent (kmol/h) |
|---|---|---|
| R1 | Ca5(PO4)3F + 5 H2SO4 + 10 H2O → 3 H3PO4 + 5 CaSO4·2H2O + HF | `ξ1 = X · n_ap` (or acid-limited, below) |
| R2 | CaCO3 + H2SO4 + H2O → CaSO4·2H2O + CO2 | `ξ2 = X_c · n_cal` (or acid-limited) |
| R3 | 4 HF + SiO2 → SiF4 + 2 H2O | `ξ3 = min( f_g · ξ1 · s / 4 , n_sil )` |
| R4 | CaSO4·2H2O + 2 HF → CaF2 + H2SO4 + 2 H2O | `ξ4 = 0.5 · f_c · ξ1` |
| R5 | 2 H3PO4 → P2O5(co-cryst) + 3 H2O | `ξ5 = 1.5 · c · ξ1` |

- Gas-destined fluorine that cannot form SiF4 (silica shortfall or `s < 1`) becomes HF(g): `n_HF(g) = f_g ξ1 − 4 ξ3`, limited by available liquid HF.
- Acid-liquor fluorine `f_a ξ1` remains as HF(aq).
- Net component generation is `G_k = Σ_r ν_{r,k} ξ_r + slip_k` (the HF(aq)→HF(g) slip moves `n_HF(g)` from liquid to gas, no element change).
- R4 is a stoichiometric construction that closes Ca, S and F when F reports to CaF2: each mol CaF2 diverts one mol gypsum and regenerates one mol H2SO4, reducing both net acid demand and net gypsum.
- R5 is a P2O5 accounting transfer (dehydration), not a kinetic reaction; its enthalpy is zero by the pseudo-component formation enthalpy.

### 2.1 Acid sizing

Net stoichometric H2SO4 demand for the desired conversions:

`n_acid,net = (5 − 0.5 f_c) ξ1 + ξ2`

because R1 consumes 5 mol H2SO4 per mol apatite and R4 returns `0.5 f_c` mol H2SO4 per mol attacked apatite.

- **`target_sulfate_excess`**: scale acid-kind feeds by `λ_a` (all acid-feed components scaled in proportion, preserving its H2SO4/water ratio) so total H2SO4 (including any H2SO4 in other feeds) equals `n_acid,net (1 + e)`. Extents remain `X n_ap` and `X_c n_cal`.
- **`fixed_feed`**: `λ_a = 1`. Calcite has first call on acid:
  `ξ2 = min(X_c n_cal, n_H2SO4,total)`, then `ξ1 = min(X n_ap, max(0, n_H2SO4,total − ξ2) / (5 − 0.5 f_c))`.
  If `ξ1 < X n_ap` the reactor is **acid-limited** (`acid_limiting = True`) and a warning is reported. Actual excess is `n_H2SO4,total / [(5 − 0.5 f_c) ξ1 + ξ2] − 1`. This priority order is a modelling assumption, not a kinetic prediction.

### 2.2 Reaction enthalpy

Standard formation enthalpies `ΔHf,298` are tabulated per component. For each reaction:

`ΔHr,298 = Σ_k ν_k ΔHf,k`  (kJ/mol extent),  `Q_rxn = Σ_r [−ΔHr,298,r · ξ_r · 1000 / 3600]` (kW).

Reaction heats use 298.15 K values with no temperature dependence or heat of crystallization. `ΔHf(P2O5,co-cryst)` is defined as `2 ΔHf(H3PO4,aq) − 3 ΔHf(H2O,l)` so that R5 carries zero enthalpy.

## 3. P2O5 accounting and the three phosphorus losses

`P2O5` equivalent of `n` kmol/h H3PO4 is `0.5 n MW_P2O5`; of apatite it is `1.5 n_ap MW_P2O5` (3 P per apatite = 1.5 P2O5).

- Feed P2O5: `P_feed = 1.5 n_ap MW_P2O5` (from fluorapatite; any other P-bearing component in a custom feed would be flagged by elemental balances and P closure, not assumed).
- Attacked P2O5: `P_att = 1.5 ξ1 MW_P2O5`.
- **Unattacked loss**: `L_un = 1.5 (n_ap − ξ1) MW_P2O5` (in unreacted fluorapatite in the cake).
- **Co-crystallized loss**: `L_cc = ξ5 MW_P2O5 = 1.5 c ξ1 MW_P2O5` (as P2O5 accounting species in the cake).
- **Water-soluble loss**: `L_ws = 0.5 n_H3PO4,cake-liq MW_P2O5`, where `n_H3PO4,cake-liq` is the H3PO4 flow remaining in the final cake liquor after N-stage countercurrent washing, expressed on a P2O5 basis.
- **Other P-bearing solids**: `L_other` is the P2O5 content of any non-built-in P-bearing solid reporting to the cake (zero for the standard feed).
- **Product P2O5**: `P_prod = 0.5 n_H3PO4,product MW_P2O5` in the bulk filtrate (product filter acid).
- **Total loss**: `L_tot = L_un + L_cc + L_ws + L_other`.
- **Recovery**: `R = 100 P_prod / P_feed`.
- **Conservation residual (computed, not forced)**: `ε_P = P_prod + L_tot − P_feed` and `ε_P% = 100 ε_P / P_feed`.

Losses are computed independently from their physical locations and the residual is reported. In `target_soluble_loss` wash mode, the wash flow is solved so `L_ws / P_feed` equals the target.

## 4. Filtration: cake retention and Ruth sizing

Two models are deliberately separate.

### 4.1 Cake retention (separation bookkeeping)

`L = r × m_dry_solids`, with `r` the user cake liquor ratio (kg liquor/kg dry solids, default 0.40).

- Dry solids = gypsum + unreacted fluorapatite + unreacted calcite + unreacted silica + CaF2 + co-cryst. P2O5 + other non-reactive solids routed to cake.
- Reactor liquid = water + H2SO4 + H3PO4 + HF(aq) + dissolved species.
- Cake liquor `L` has the reactor liquid composition and is retained with the cake: `n_cake,liq,k = L · w_liq,k`.
- Bulk filtrate (product acid) = reactor liquid − cake liquor; its composition gives the filter-acid strength and the product P2O5.
- Final wet cake = dry solids + final cake liquor after washing.
- Slurry solids at filtration = dry solids / (dry solids + reactor liquid), reported against the guide's 48 wt% target but not forced. Slurry holdup at residence time `τ`: `m_slurry · τ` (6 h).

### 4.2 Ruth constant-pressure sizing

For cake formation time `t_f = t_cycle × form_fraction`:

`(μ α c_s / (2 ΔP)) v² + (μ R_m / ΔP) v = t_f`

with `a = μ α c_s / (2 ΔP)`, `b = μ R_m / ΔP`, positive root `v = (−b + √(b² + 4 a t_f)) / (2 a)` (m³ filtrate/m²).

- `c_s = m_dry_solids / V_filtrate,h` (kg dry solids per m³ bulk filtrate), `V_filtrate,h = m_bulk / ρ_filtrate`.
- `A = (m_dry_solids / t_cycle) / (c_s v)`; the filtrate-volume balance `V_h / A = v (t_cycle / t_f)` gives the same area by construction.
- Filtrate flux = `V_h / A`; P2O5 flux = `P_prod / A` converted to t P2O5/(m²·d).
- α, Rm, ΔP, cycle time, sector fractions, density and viscosity are user inputs (defaults from the guide where published; density and viscosity assumed). Wash/dry hydraulics are not solved separately; their cycle fractions only set `t_f`. Cake retention `r` is independent of Ruth sizing.

## 5. Flash cooler / energy balance

The integrated reactor + flash cooler is solved as one enthalpy balance. External feeds are heated from their inlet temperature to `T_reactor`; internal wash recycle returns at `T_flash` and cancels in the overall balance.

`Q_sens = Σ_f m_f cp_f (T_reactor − T_in,f) / 3600` (kW)

`Q_dil = [m_H3PO4 · q_sol,H3PO4 + m_H2SO4,fed · q_dil,H2SO4] / 3600` (kW)

`Q_cool = m_slurry · cp_slurry · max(0, T_reactor − T_flash) / 3600` (kW)

`Q_net = Q_rxn + Q_dil + Q_extra − Q_sens − Q_loss − Q_cool` (kW)

`ṁ_H2O,evap = 3600 Q_net / Δh_vap(T_flash)` (kg/h)

- If `Q_net ≤ 0`: evaporation is zero, status `heat_deficit_no_evaporation`, and the negative residual `Q_net` is reported (no hidden heat source). If available liquid water is insufficient, evaporation is capped, status `water_limited`, and unremoved heat is reported as residual.
- Water vapour pressure: Antoine equation `log10(P/mmHg) = 8.07131 − 1730.63/(233.426 + T/°C)` (valid 1–100 °C), giving `P_sat(75 °C) = 0.3855 bar`.
- Latent heat: steam-table interpolation at 0/25/50/75/100 °C (2500.9/2441.7/2382.0/2321.0/2256.9 kJ/kg), Watson correlation outside 0–100 °C.
- Flash modes: `temperature` uses `T_flash` and checks specified pressure against `P_sat(T_flash)` (warns if >5% difference); `pressure` sets `T_flash = T_sat(P)` from the inverse Antoine equation, which must not exceed `T_reactor`.
- `Q_rxn` is the sum of R1–R5 heat releases at 298.15 K. `q_sol,H3PO4 = +143 kJ/kg H3PO4` and `q_dil,H2SO4 = −22.7 kJ/kg pure H2SO4` are user-editable lumped heats of solution/dilution.
- The energy residual `Q_net − Q_evap` and status (`closed`, `closed_within_water_limit` if capped but residual zero, `heat_deficit_no_evaporation`, `water_limited`) are always reported.

## 6. Filtration liquid split and N-stage countercurrent washing

Let reactor liquid have component mole flows `N_k` (kmol/h) and mass `M_liq`. Cake liquor retention removes fraction `φ = L / M_liq`, leaving bulk filtrate `B_k = N_k (1 − φ)` and cake liquor `L_k = φ N_k`. The wash feed is `L` (kg/h) of retained liquor with the reactor liquid composition (component flows `L_k`).

### 6.1 Stage model

The cascade has stages `i = 1..N` (stage 1 adjacent to the cake feed, stage N adjacent to fresh wash). Each stage is ideal: the liquid on both outlets has the same composition. With `W` the wash-liquid mass flow and `y_i,k` the liquid mass fraction of component k on stage i:

`L y_{i−1,k} + W y_{i+1,k} = (L + W) y_{i,k}`,  `i = 1..N`

with boundary conditions `y_0 = y_feed` (cake liquor) and `y_{N+1} = y_wash` (fresh wash). The full vector of liquid components (water, H3PO4, H2SO4, HF and any dissolved species) is solved simultaneously as a tridiagonal linear system. Outlets: final cake liquor `L y_N`; stage-1 overflow (wash filtrate) `W y_1`, which is recycled internally to attack. There are no independent dilution steps.

For a solute absent from the wash, the remaining fraction in the final cake liquor is

`f = (R − 1)/(R^(N+1) − 1)`, `R = W/L`, limit `f → 1/(N+1)` as `R → 1`.

For `R = 2, N = 3`, `f = 0.0667` vs `(1/(1+R))^3 = 0.0370` for three independent dilutions. Overall wash balance: `L y_0 = L y_N + W y_1`.

Stage efficiency `η < 1` is a documented shortcut: `N_eff = η N`; if `N_eff` is integral the corresponding ideal-stage solution is used, otherwise the result is linearly interpolated between the two bracketing integer ideal-stage solutions. It is not a Murphree or mass-transfer model.

### 6.2 Recycle coupling

The wash filtrate (`W y_1`) returns to attack/digestion. Reactor liquid is `N_k = B_k^0 + R_k`, where `B_k^0` is the base liquid inventory from external feeds, reactions and flash evaporation, and `R_k` is the recycle. The reactor liquid composition determines cake liquor and wash feed, which determine `R_k`. The recycle fixed point `R = F(R)` is solved by a damped fixed-point iteration with a SciPy least-squares fallback. For each trial wash flow the inner recycle loop is converged, the energy balance is re-evaluated with the scaled wash feed, and the soluble P2O5 loss is compared with the target. In `target_soluble_loss` mode, Brent's method solves the outer wash-flow target (with an adaptive feasibility bracket); in `fixed_wash_flow` the entered flow is used.

### 6.3 Water balance

External water in = water in all enabled feeds. Reaction water consumed = `10 ξ1 + ξ2 − 2 ξ3 − 2 ξ4 − 3 ξ5` (kmol/h, × MW_water for kg/h; negative means net production). Products water = filter acid + final cake liquor + off-gas water (evaporated flash water + any water vapour from reactions in off-gas accounting). Residual = products − (external − reaction consumed) and is reported.

## 7. Unit operations and stream topology

1. **Attack / digestion & flash cooler** – external rock, acid and recycled wash filtrate enter; reaction occurs; off-gas (vapour, CO2, SiF4, HF(g)) leaves; cooled slurry goes to filtration.
2. **Filtration** – bulk filtrate = product acid; cake + retained liquor goes to washing.
3. **Countercurrent washing** – N stages; fresh wash water enters stage N; wash filtrate from stage 1 recycles to attack; washed gypsum cake leaves.
4. Overall products = product acid + final gypsum cake + off-gas.

The PFD generated in `plots.py` is restricted to this DH route.

## 8. Balances

- **Unit mass balances:** inlets vs outlets for attack+flash, filtration, washing, and overall; residual and status (`CLOSED` if within tolerance, otherwise `OPEN`) reported.
- **Component balances:** `feed_k + G_k = product_k` (products = product acid + final cake + off-gas), residual in kmol/h and %, status per component.
- **Elemental balances:** atom flows from formula-derived element counts; feed vs products for every element; coverage % of feed/product mass with formulas. If custom formula-less components are present, coverage is reported and the elemental check is marked INFO instead of being silently computed on partial data.
- **Fluorine closure:** F fed in fluorapatite (and any CaF2 feed) vs F in acid + final cake (CaF2, unreacted apatite, CaF2 feed) + off-gas (SiF4, HF(g)).
- **Impurity closure:** every non-built-in component is routed to product acid, cake or (if gas) off-gas by user split; feed vs sum of destinations residual reported.
