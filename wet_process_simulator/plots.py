"""Plots: WPPA dihydrate PFD, energy/loss breakdowns and sensitivity sweeps.

The process flow diagram is deliberately restricted to the wet-process
phosphoric acid dihydrate route modelled in this package.  No other process
route or equipment is implied.
"""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

from .flowsheet import SimulationResult, solve_flowsheet
from .inputs import Scenario

DH_NOTE = "Wet-process phosphoric acid - dihydrate (DH) route only"


def draw_pfd(result: SimulationResult, path: str | Path) -> Path:
    """Draw a compact PFD for the modelled DH flowsheet with stream labels."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    perf = result.performance
    fig, ax = plt.subplots(figsize=(16, 9), dpi=150)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def box(x, y, label, sub="", face="#e8f1fb", w=18.0, h=10.0, fs=10.5, subfs=8.0):
        patch = FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.25,rounding_size=1.0",
                               linewidth=1.6, edgecolor="#1f3b5c", facecolor=face, zorder=3)
        ax.add_patch(patch)
        ax.text(x, y + (h * 0.16 if sub else 0), label, ha="center", va="center", fontsize=fs,
                fontweight="bold", zorder=4, linespacing=1.15)
        if sub:
            ax.text(x, y - h * 0.24, sub, ha="center", va="center", fontsize=subfs, color="#243447",
                    zorder=4, linespacing=1.2)
        return x, y, w, h

    def arrow(p0, p1, label="", color="#1f3b5c", offset=(0, 1.4), lw=1.8, fs=7.8, ha="center"):
        arr = FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=15, linewidth=lw,
                              color=color, shrinkA=1, shrinkB=1, zorder=2)
        ax.add_patch(arr)
        if label:
            mx, my = (p0[0] + p1[0]) / 2 + offset[0], (p0[1] + p1[1]) / 2 + offset[1]
            ax.text(mx, my, label, ha=ha, va="bottom", fontsize=fs, color="#111111",
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=0.5), zorder=6, linespacing=1.15)

    def poly_arrow(points, label="", color="#1f3b5c", lw=2.0, ls="-", fs=7.8, label_xy=None, ha="center"):
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]
        ax.plot(xs[:-1], ys[:-1], color=color, lw=lw, ls=ls, zorder=2, solid_capstyle="round")
        arr = FancyArrowPatch(points[-2], points[-1], arrowstyle="-|>", mutation_scale=16, linewidth=lw,
                              color=color, ls=ls, shrinkA=0, shrinkB=1, zorder=2)
        ax.add_patch(arr)
        if label and label_xy is not None:
            ax.text(label_xy[0], label_xy[1], label, ha=ha, va="bottom", fontsize=fs, color="#111111",
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.5), zorder=6, linespacing=1.15)

    tr = result.scenario.conditions.reactor_temperature_c
    tf = result.energy.flash_temperature_c
    c = result.scenario.conditions
    rock_t = result.scenario.feeds[0].temperature_c if result.scenario.feeds else float("nan")
    recycle_t_d = result.streams["wash_recycle"].mass_kg_h() * 24 / 1000
    slurry_t_d = perf.get("slurry_mass_flow_kg_h", 0.0) * 24 / 1000
    evap_t_d = perf.get("water_evaporated_t_d", 0.0)

    # Main equipment row
    box(23, 62, "Attack & digestion\n(stirred tank reactor)",
        f"{tr:.1f} C; holdup {perf.get('slurry_holdup_t', 0):,.0f} t ({c.residence_time_h:g} h)", face="#e3eefc", w=18, h=12)
    box(49, 62, "Flash cooler / evaporator",
        f"{tf:.1f} C; {perf.get('flash_cooling_duty_mw', 0):.1f} MW\nevap. {evap_t_d:,.0f} t/d", face="#fdf1dc", w=18, h=12)
    box(75, 62, "Gypsum filtration\n(Ruth constant pressure)",
        f"L/D = {c.cake_liquor_ratio_kg_per_kg:.2f}; area {perf.get('filter_area_m2', float('nan')):,.0f} m2", face="#e7f6ea", w=18, h=12)

    # Feed / product / by-product boxes
    box(5, 85, "Phosphate rock", f"{perf.get('rock_consumption_t_d', 0):,.0f} t/d\n(T = {rock_t:.0f} C)", face="#f2f2f2", w=13, h=9)
    box(5, 62, "Sulfuric acid\n(98 wt%)", f"{perf.get('sulfuric_acid_solution_t_d', 0):,.0f} t/d\nexcess {perf.get('actual_sulfate_excess_pct', 0):.2f}%", face="#f2f2f2", w=13, h=10)
    box(8, 32, "Product filter acid", f"{perf.get('filter_acid_flow_t_d', 0):,.0f} t/d\n{perf.get('filter_acid_p2o5_wt_pct', 0):.2f} wt% P2O5\n({perf.get('filter_acid_h3po4_wt_pct', 0):.2f} wt% H3PO4)", face="#dff3f7", w=16, h=10.5)
    box(50, 88, "Off-gas treatment", f"{perf.get('offgas_t_d', 0):,.0f} t/d: H2O + CO2 + SiF4 + HF", face="#f7e6e6", w=20, h=8)
    box(74.5, 32, f"Countercurrent washing ({int(c.wash_stages)} stages)",
        f"wash water {perf.get('wash_water_t_d', 0):,.0f} t/d\nsoluble loss {perf.get('water_soluble_loss_pct_feed', 0):.2f}% of feed P2O5", face="#e7f6ea", w=19, h=11, subfs=7.2)
    box(50, 12, "Wash water", f"{perf.get('wash_water_t_d', 0):,.0f} t/d fresh\n(to stage {int(c.wash_stages)})", face="#f2f2f2", w=16, h=9)
    box(94, 32, "Gypsum cake", f"{perf.get('final_wet_cake_t_d', 0):,.0f} t/d wet\n{perf.get('dry_gypsum_t_d', 0):,.0f} t/d dry", face="#dff3f7", w=10.5, h=10)

    # Arrows: feeds to attack
    arrow((9.5, 80.2), (17.0, 68.3), f"rock {perf.get('rock_consumption_t_d', 0):,.0f} t/d",
          offset=(0.0, 3.8), fs=7.6)
    arrow((11.6, 62), (14.0, 62), f"acid {perf.get('sulfuric_acid_solution_t_d', 0):,.0f} t/d", offset=(-0.6, 5.0), fs=7.0)
    # Attack -> flash -> filter
    arrow((32.2, 62), (39.8, 62), f"slurry {slurry_t_d:,.0f} t/d\n{perf.get('slurry_solids_content_wt_pct', 0):.1f} wt% solids",
          offset=(0.0, 3.6), fs=7.2)
    arrow((58.2, 62), (65.8, 62), "cooled\nslurry", offset=(0.0, 3.6), fs=7.3)
    # Flash -> off-gas
    arrow((50, 68.3), (50, 83.8), f"vapour + gases\n{perf.get('offgas_t_d', 0):,.0f} t/d", offset=(1.5, 0.0), fs=7.6)
    # Filter -> washing (cake)
    arrow((75, 55.8), (75, 37.8), f"cake + retained liquor\n{result.filtration['wet_cake_to_wash_kg_h'] * 24 / 1000:,.0f} t/d",
          offset=(3.8, 0.0), fs=7.4)
    # Wash water -> washing
    arrow((56.5, 16.4), (66.4, 27.7), f"wash water\n{perf.get('wash_water_t_d', 0):,.0f} t/d", color="#1f618d", offset=(-1.0, -1.0), fs=7.4)
    # Washing -> gypsum cake
    arrow((84.2, 32), (88.4, 32), f"cake {perf.get('final_wet_cake_t_d', 0):,.0f} t/d wet\n{perf.get('dry_gypsum_t_d', 0):,.0f} t/d dry",
          offset=(0.0, 4.4), fs=6.8)

    # Internal recycle: wash filtrate -> attack (dashed red)
    poly_arrow([(64.8, 32), (60.0, 32), (60.0, 44.0), (23.0, 44.0), (23.0, 55.8)],
               label=f"wash filtrate recycle to attack: {recycle_t_d:,.0f} t/d (internal)",
               color="#b03a2e", lw=2.1, ls="--", fs=7.6, label_xy=(42.0, 44.6))
    # Product acid: filter -> product box (solid green), with a line hop where it crosses the recycle
    poly_arrow([(69.0, 55.8), (69.0, 49.2), (8.0, 49.2), (8.0, 37.5)],
               label=f"filter acid product: {perf.get('filter_acid_flow_t_d', 0):,.0f} t/d at {perf.get('filter_acid_p2o5_wt_pct', 0):.2f} wt% P2O5",
               color="#117a65", lw=2.2, fs=7.8, label_xy=(38.0, 49.8))
    ax.plot([23.0], [49.2], marker="o", ms=5.5, mfc="white", mec="#b03a2e", mew=1.2, zorder=5)

    # Stream summary table (bottom-left)
    tbl_lines = [
        "Key calculated stream flows (t/d):",
        f"  Rock feed:                       {perf.get('rock_consumption_t_d', 0):>9,.1f}",
        f"  H2SO4 98 wt% feed:               {perf.get('sulfuric_acid_solution_t_d', 0):>9,.1f}",
        f"  Wash water (fresh):              {perf.get('wash_water_t_d', 0):>9,.1f}",
        f"  Wash recycle to attack:          {recycle_t_d:>9,.1f}",
        f"  Reactor slurry:                  {slurry_t_d:>9,.1f}",
        f"  Filter acid product:             {perf.get('filter_acid_flow_t_d', 0):>9,.1f}",
        f"  Final wet gypsum cake:           {perf.get('final_wet_cake_t_d', 0):>9,.1f}",
        f"  Off-gas (incl. evaporated water):{perf.get('offgas_t_d', 0):>9,.1f}",
    ]
    ax.text(2.0, 23.0, "\n".join(tbl_lines), fontsize=7.6, va="top", family="monospace",
            bbox=dict(boxstyle="round,pad=0.45", facecolor="#fbfbfb", edgecolor="#9aa5b1"), zorder=4)
    ax.text(2.0, 98.5, "WPPA dihydrate route - attack/digestion, flash cooler, gypsum filtration, countercurrent washing",
            fontsize=13.5, fontweight="bold", va="top")
    ax.text(2.0, 94.6, DH_NOTE + " | " + result.scenario.name, fontsize=8.8, color="#444444", va="top")
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def plot_energy_breakdown(result: SimulationResult, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    e = result.energy
    labels = ["Reaction heat\n(R1-R5)", "H3PO4 solution\n+ H2SO4 dilution", "Feed sensible\nheating"]
    values = [e.reaction_heat_kw / 1000.0, e.dilution_heat_kw / 1000.0, -e.sensible_heat_kw / 1000.0]
    colors = ["#c0392b", "#e67e22", "#2e86c1"]
    fig, ax = plt.subplots(figsize=(9, 5), dpi=150)
    bars = ax.bar(labels, values, color=colors, edgecolor="black", linewidth=0.6)
    for b, v in zip(bars, values):
        ax.text(b.get_x() + b.get_width() / 2, v + (1.0 if v >= 0 else -2.2),
                f"{v:+.1f} MW", ha="center", fontsize=9.5, fontweight="bold")
    net = e.net_heat_available_kw / 1000.0
    ax.axhline(0, color="black", lw=0.8)
    ax.set_ylabel("MW (positive = heat available)")
    ax.set_title(f"Attack + flash energy balance (net {net:+.1f} MW -> {e.water_evaporated_kg_h * 24.0 / 1000.0:,.0f} t/d evaporated)")
    ax.grid(axis="y", alpha=0.3)
    ax.set_ylim(min(values) * 1.25 - 2, max(values) * 1.18 + 4)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_losses(result: SimulationResult, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    l = result.losses
    labels = ["Unattacked\nP2O5", "Co-crystallized\nP2O5", "Water-soluble\nP2O5 in cake liquor", "Recovered\nproduct P2O5"]
    vals = [l.unattacked_loss_pct_feed, l.cocrystallized_loss_pct_feed, l.water_soluble_loss_pct_feed, l.recovery_pct]
    colors = ["#95a5a6", "#e67e22", "#c0392b", "#27ae60"]
    fig, ax = plt.subplots(figsize=(9, 4.8), dpi=150)
    bars = ax.bar(labels, vals, color=colors, edgecolor="black", linewidth=0.6)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.8, f"{v:.2f}%", ha="center", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 105)
    ax.set_ylabel("% of feed P2O5")
    ax.set_title("Phosphorus (P2O5-equivalent) distribution around the plant")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Sensitivity analysis
# ---------------------------------------------------------------------------
SensitivitySpec = Tuple[str, str, Callable[[Scenario, float], None], List[float], str]


def _set_condition(attr: str, value: float, cast: Callable = float):
    def apply(sc: Scenario, v: float) -> None:
        setattr(sc.conditions, attr, cast(v))
    return apply


def default_sensitivity_specs() -> List[SensitivitySpec]:
    def set_temp(sc: Scenario, v: float) -> None:
        sc.conditions.reactor_temperature_c = float(v)
        sc.conditions.flash_temperature_c = float(v)

    return [
        ("attack_efficiency", "Attack efficiency X (-)", _set_condition("attack_efficiency", 0.0), [0.97, 0.98, 0.985, 0.99, 0.995, 1.0], "P2O5 recovery (%)"),
        ("sulfate_excess", "Target sulfate excess (-)", _set_condition("sulfate_excess_fraction", 0.0), [0.01, 0.02, 0.025, 0.035, 0.05, 0.08], "Acid feed (t/d) / free acid (%)"),
        ("wash_stages", "Countercurrent wash stages N (-)", _set_condition("wash_stages", 0.0, int), [1, 2, 3, 4, 5, 6], "Wash water (t/d) / soluble loss (%)"),
        ("cake_liquor_ratio", "Cake liquor ratio L/dry solids (kg/kg)", _set_condition("cake_liquor_ratio_kg_per_kg", 0.0), [0.30, 0.35, 0.40, 0.45, 0.50], "Wash water (t/d) / filter acid (wt% P2O5)"),
        ("temperature", "Reactor + flash temperature (C)", set_temp, [60.0, 65.0, 70.0, 75.0, 80.0], "Evaporation (t/d) / product acid (wt% P2O5)"),
    ]


def run_sensitivity(base: Scenario, specs: Optional[List[SensitivitySpec]] = None,
                    progress: Optional[Callable[[str], None]] = None) -> pd.DataFrame:
    """One-at-a-time sweeps around a scenario.  Infeasible points are skipped."""
    specs = specs or default_sensitivity_specs()
    rows: List[dict] = []
    for sweep, label, apply, values, _ in specs:
        for v in values:
            sc = copy.deepcopy(base)
            apply(sc, v)
            try:
                res = solve_flowsheet(sc)
            except Exception as exc:  # noqa: BLE001
                rows.append({"sweep": sweep, "sweep_label": label, "x": v, "feasible": False,
                             "note": f"{type(exc).__name__}: {exc}"})
                if progress:
                    progress(f"{sweep}={v}: infeasible ({exc})")
                continue
            p = res.performance
            rows.append({
                "sweep": sweep, "sweep_label": label, "x": v, "feasible": True, "note": "",
                "p2o5_product_t_d": p["p2o5_product_t_d"],
                "p2o5_recovery_pct": p["p2o5_recovery_pct"],
                "filter_acid_p2o5_wt_pct": p["filter_acid_p2o5_wt_pct"],
                "filter_acid_flow_t_d": p["filter_acid_flow_t_d"],
                "dry_gypsum_t_d": p["dry_gypsum_t_d"],
                "sulfuric_acid_solution_t_d": p["sulfuric_acid_solution_t_d"],
                "wash_water_t_d": p["wash_water_t_d"],
                "water_soluble_loss_pct_feed": p["water_soluble_loss_pct_feed"],
                "water_evaporated_t_d": p["water_evaporated_t_d"],
                "flash_cooling_duty_mw": p["flash_cooling_duty_mw"],
                "slurry_solids_content_wt_pct": p["slurry_solids_content_wt_pct"],
                "slurry_holdup_t": p["slurry_holdup_t"],
                "filter_area_m2": p["filter_area_m2"],
                "unattacked_loss_pct_feed": p["unattacked_loss_pct_feed"],
                "cocrystallized_loss_pct_attacked": p["cocrystallized_loss_pct_attacked"],
            })
            if progress:
                progress(f"{sweep}={v}: recovery={p['p2o5_recovery_pct']:.3f}%, acid={p['filter_acid_p2o5_wt_pct']:.2f} wt%")
    return pd.DataFrame(rows)


def plot_sensitivity(df: pd.DataFrame, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    sweeps = [s for s in df["sweep"].unique()]
    n = len(sweeps)
    ncols = 2
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(13, 4.2 * nrows), dpi=150)
    axes = np.atleast_1d(axes).ravel()
    green, blue, red, orange = "#1e8449", "#1f618d", "#b03a2e", "#ca6f1e"
    for ax, sweep in zip(axes, sweeps):
        sub = df[(df["sweep"] == sweep) & (df["feasible"])].sort_values("x")
        if sub.empty:
            ax.set_visible(False)
            continue
        x = sub["x"].astype(float)
        label = sub["sweep_label"].iloc[0]
        ax2 = None
        if sweep == "attack_efficiency":
            ax.plot(x * 100, sub["p2o5_recovery_pct"], "o-", color=green, label="P2O5 recovery (%)")
            ax.plot(x * 100, sub["unattacked_loss_pct_feed"] + sub["water_soluble_loss_pct_feed"] + sub["cocrystallized_loss_pct_attacked"] * x, "s--", color=red, label="Total loss (% feed)")
            ax.set_xlabel("Attack efficiency X (%)"); ax.set_ylabel("%")
        elif sweep == "sulfate_excess":
            ax.plot(x * 100, sub["sulfuric_acid_solution_t_d"], "o-", color=blue, label="H2SO4 98 wt% (t/d)")
            ax.set_xlabel("Sulfate excess (%)"); ax.set_ylabel("t/d", color=blue)
            ax2 = ax.twinx()
            ax2.plot(x * 100, sub["filter_acid_p2o5_wt_pct"], "s--", color=orange, label="Filter acid (wt% P2O5)")
            ax2.set_ylabel("Filter acid wt% P2O5", color=orange)
        elif sweep == "wash_stages":
            ax.plot(x, sub["wash_water_t_d"], "o-", color=blue, label="Wash water (t/d)")
            ax.set_xlabel("Wash stages N"); ax.set_ylabel("Wash water (t/d)", color=blue)
            ax2 = ax.twinx()
            ax2.plot(x, sub["water_soluble_loss_pct_feed"], "s--", color=red, label="Soluble P2O5 loss (% feed)")
            ax2.set_ylabel("Soluble loss (% feed)", color=red)
        elif sweep == "cake_liquor_ratio":
            ax.plot(x, sub["wash_water_t_d"], "o-", color=blue, label="Wash water (t/d)")
            ax.set_xlabel("Cake liquor ratio L/D (kg/kg)"); ax.set_ylabel("Wash water (t/d)", color=blue)
            ax2 = ax.twinx()
            ax2.plot(x, sub["filter_acid_p2o5_wt_pct"], "s--", color=orange, label="Filter acid (wt% P2O5)")
            ax2.set_ylabel("Filter acid wt% P2O5", color=orange)
        elif sweep == "temperature":
            ax.plot(x, sub["water_evaporated_t_d"], "o-", color=red, label="Water evaporated (t/d)")
            ax.set_xlabel("Reactor/flash temperature (C)"); ax.set_ylabel("Evaporated water (t/d)", color=red)
            ax2 = ax.twinx()
            ax2.plot(x, sub["filter_acid_p2o5_wt_pct"], "s--", color=orange, label="Filter acid (wt% P2O5)")
            ax2.set_ylabel("Filter acid wt% P2O5", color=orange)
        else:
            ax.plot(x, sub["p2o5_product_t_d"], "o-")
            ax.set_xlabel(label)
        ax.set_title(label, fontsize=10)
        ax.grid(alpha=0.3)
        h1, l1 = ax.get_legend_handles_labels()
        if ax2 is not None:
            h2, l2 = ax2.get_legend_handles_labels()
            ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="best")
        else:
            ax.legend(h1, l1, fontsize=7.5, loc="best")
    for ax in axes[len(sweeps):]:
        ax.set_visible(False)
    fig.suptitle("One-at-a-time sensitivity around the reference DH scenario", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path
