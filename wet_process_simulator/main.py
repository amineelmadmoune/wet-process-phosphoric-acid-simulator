"""Command-line interface for the wet-process phosphoric acid DH simulator.

Examples
--------
    python -m wet_process_simulator.main run-reference --outdir outputs/reference
    python -m wet_process_simulator.main run --scenario my_case.json --outdir outputs/my_case
    python -m wet_process_simulator.main init-scenario my_case.json
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import List, Optional, Sequence

from .flowsheet import solve_flowsheet
from .inputs import Scenario, reference_scenario, validate_scenario
from .performance import headline_kpis
from .reporting import generate_outputs
from .validation import compare_to_reference, internal_consistency_checks, reference_summary


def _print_summary(res, elapsed: Optional[float] = None) -> None:
    print("=" * 78)
    print(f"Scenario: {res.scenario.name}")
    print("=" * 78)
    for label, value, unit in headline_kpis(res.performance):
        print(f"  {label:<32s} {value:>14,.3f} {unit}")
    print("-" * 78)
    print("  Losses (% of feed P2O5): "
          f"unattacked {res.losses.unattacked_loss_pct_feed:.3f} | "
          f"co-cryst. {res.losses.cocrystallized_loss_pct_feed:.3f} "
          f"({res.losses.cocrystallized_loss_pct_of_attacked:.3f}% of attacked) | "
          f"water-soluble {res.losses.water_soluble_loss_pct_feed:.3f}")
    print(f"  Filter acid: {res.performance['filter_acid_flow_t_d']:,.2f} t/d at "
          f"{res.performance['filter_acid_p2o5_wt_pct']:.3f} wt% P2O5 "
          f"({res.performance['filter_acid_h3po4_wt_pct']:.3f} wt% H3PO4)")
    print(f"  Gypsum: {res.performance['dry_gypsum_t_d']:,.2f} t/d dry "
          f"({res.performance['gypsum_factor_t_per_t_p2o5']:.3f} t/t P2O5); "
          f"wet cake {res.performance['final_wet_cake_t_d']:,.2f} t/d")
    print(f"  Slurry solids: {res.performance['slurry_solids_content_wt_pct']:.2f} wt% "
          f"(target {res.performance['slurry_solids_target_wt_pct']:.2f} wt%); "
          f"flash evap. {res.performance['water_evaporated_t_d']:,.1f} t/d at "
          f"{res.performance['flash_cooling_duty_mw']:.2f} MW")
    print(f"  Overall mass balance error: {res.overall_balance['error_kg_h']:+.4e} kg/h "
          f"({res.overall_balance['error_pct']:+.3e} %) [{res.overall_balance['status']}]")
    print(f"  P2O5 conservation residual: {res.losses.conservation_error_kg_h:+.4e} kg/h; "
          f"energy residual: {res.energy.energy_balance_error_kw:+.4e} kW")
    cons = internal_consistency_checks(res)
    n_fail = int((cons["status"] == "FAIL").sum())
    print(f"  Consistency checks: {len(cons) - n_fail}/{len(cons)} PASS, {n_fail} FAIL")
    ref = compare_to_reference(res)
    ref_rows = ref[ref["reference"].notna()]
    n_dev = int((ref_rows["status"] == "DEVIATION").sum())
    print(f"  Reference comparison: {len(ref_rows) - n_dev}/{len(ref_rows)} PASS, {n_dev} DEVIATION")
    for _, row in ref_rows[ref_rows["status"] == "DEVIATION"].iterrows():
        print(f"    DEVIATION {row['key']}: model {row['value']:.4g} vs reference {row['reference']:.4g} "
              f"(delta {row['delta_vs_reference']:+.4g}, band +/-{row['tolerance']:.4g})")
    warn = [d for d in res.diagnostics if d["level"] in ("warning", "error")]
    if warn:
        print("  Diagnostics:")
        for d in warn:
            print(f"    [{d['level'].upper()}] {d['source']}: {d['message']}")
    if elapsed is not None:
        print(f"  Elapsed: {elapsed:.2f} s")
    print()


def cmd_run_reference(args: argparse.Namespace) -> int:
    scenario = reference_scenario()
    if args.rock_t_d:
        for feed in scenario.feeds:
            if feed.kind == "rock":
                feed.total_kg_per_h = args.rock_t_d * 1000.0 / 24.0
    return _run(scenario, args)


def cmd_run(args: argparse.Namespace) -> int:
    scenario = Scenario.load_json(args.scenario)
    return _run(scenario, args)


def _run(scenario: Scenario, args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    try:
        res = solve_flowsheet(scenario)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 2
    elapsed = time.perf_counter() - t0
    _print_summary(res, elapsed)
    outdir = Path(args.outdir)
    t1 = time.perf_counter()
    try:
        files = generate_outputs(
            res, outdir, make_plots=not args.no_plots, make_sensitivity=not args.no_sensitivity,
            progress=(lambda m: print("  [output]", m)) if args.verbose else None,
        )
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR while exporting outputs: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 3
    print(f"Outputs written to {outdir.resolve()} in {time.perf_counter() - t1:.2f} s:")
    for key in ("report_md", "workbook", "pfd", "sensitivity_csv", "sensitivity_plot", "scenario_json", "summary_json"):
        if key in files:
            print(f"  {key:<18s} {files[key]}")
    print(f"  {'csv directory':<18s} {outdir / 'csv'}")
    return 0


def cmd_init_scenario(args: argparse.Namespace) -> int:
    scenario = reference_scenario()
    if args.blank:
        scenario.name = "New WPPA dihydrate scenario"
        scenario.description = "Edit feeds, conditions, energy and filter settings."
    path = scenario.save_json(args.path)
    print(f"Wrote scenario template to {path}")
    w, e = validate_scenario(scenario)
    if e:
        print("Validation errors:", *e, sep="\n  - ")
        return 2
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    scenario = Scenario.load_json(args.scenario)
    warnings, errors = validate_scenario(scenario)
    if warnings:
        print("Warnings:")
        for x in warnings:
            print("  -", x)
    if errors:
        print("Errors:")
        for x in errors:
            print("  -", x)
        return 1
    print("Scenario is valid.")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="wet_process_simulator",
        description="Wet-process phosphoric acid (dihydrate route) simulator - stoichiometric reactor, "
                    "flash energy balance, Ruth filtration, countercurrent washing and recycle.",
    )
    sub = p.add_subparsers(dest="command", required=True)

    def add_common(sp: argparse.ArgumentParser) -> None:
        sp.add_argument("--outdir", default="outputs/reference", help="Output directory (default: outputs/reference)")
        sp.add_argument("--no-plots", action="store_true", help="Skip PFD and chart generation")
        sp.add_argument("--no-sensitivity", action="store_true", help="Skip one-at-a-time sensitivity sweeps")
        sp.add_argument("--verbose", action="store_true", help="Print export progress")

    pr = sub.add_parser("run-reference", help="Solve the built-in MaximaLabs reference scenario")
    add_common(pr)
    pr.add_argument("--rock-t-d", type=float, default=None, help="Optional override of rock feed, t/d (resizes rock only)")
    pr.set_defaults(func=cmd_run_reference)

    prun = sub.add_parser("run", help="Solve a scenario JSON file")
    prun.add_argument("--scenario", required=True, help="Path to scenario JSON")
    add_common(prun)
    prun.set_defaults(func=cmd_run)

    pi = sub.add_parser("init-scenario", help="Write a scenario JSON template")
    pi.add_argument("path", help="Output JSON path")
    pi.add_argument("--blank", action="store_true", help="Use a generic name/description")
    pi.set_defaults(func=cmd_init_scenario)

    pv = sub.add_parser("validate", help="Validate a scenario JSON without solving")
    pv.add_argument("--scenario", required=True, help="Path to scenario JSON")
    pv.set_defaults(func=cmd_validate)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
