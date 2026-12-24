"""Overall, unit-wise, component-wise and elemental balance verification."""

from __future__ import annotations

from typing import Dict, Iterable, List, Mapping, Sequence, Tuple

import pandas as pd

from .components import ATOMIC_WEIGHTS, ComponentRegistry
from .streams import Stream, stream_mass_closure


def overall_mass_balance(feed_streams: Sequence[Stream], product_streams: Sequence[Stream]) -> Dict[str, float]:
    c = stream_mass_closure(feed_streams, product_streams)
    c["in_t_d"] = c["in_kg_h"] * 24.0 / 1000.0
    c["out_t_d"] = c["out_kg_h"] * 24.0 / 1000.0
    c["error_t_d"] = c["error_kg_h"] * 24.0 / 1000.0
    c["status"] = "CLOSED" if abs(c["error_pct"]) < 1e-6 else "OPEN"
    return c


def unit_mass_balances(units: Sequence[Tuple[str, str, Sequence[Stream], Sequence[Stream]]]) -> List[dict]:
    """units = [(unit_name, description, inlet_streams, outlet_streams), ...]."""
    rows: List[dict] = []
    for name, description, ins, outs in units:
        c = stream_mass_closure(ins, outs)
        rows.append({
            "unit": name, "description": description,
            "inlet_streams": ", ".join(s.name for s in ins),
            "outlet_streams": ", ".join(s.name for s in outs),
            "in_kg_h": c["in_kg_h"], "out_kg_h": c["out_kg_h"],
            "error_kg_h": c["error_kg_h"], "error_pct": c["error_pct"],
            "status": "CLOSED" if abs(c["error_pct"]) < 1e-6 else "OPEN",
        })
    return rows


def component_balance_table(
    feed_streams: Sequence[Stream],
    product_streams: Sequence[Stream],
    net_generation_kmol_h: Mapping[str, float],
    registry: ComponentRegistry,
) -> pd.DataFrame:
    """Feed + reaction generation vs product for every component.

    Reactive species need not have feed = product; the residual after adding
    the calculated net reaction generation must close.
    """
    rows: List[dict] = []
    for key in registry.keys():
        comp = registry[key]
        feed = sum(s.moles_kmol_h.get(key, 0.0) for s in feed_streams)
        product = sum(s.moles_kmol_h.get(key, 0.0) for s in product_streams)
        gen = float(net_generation_kmol_h.get(key, 0.0))
        expected = feed + gen
        residual = product - expected
        scale = max(abs(feed) + abs(gen), abs(product), 1e-9)
        rows.append({
            "component": key, "name": comp.name, "formula": comp.formula or "",
            "phase": comp.phase, "role": comp.role,
            "feed_kmol_h": feed, "reaction_generation_kmol_h": gen,
            "expected_product_kmol_h": expected, "product_kmol_h": product,
            "residual_kmol_h": residual, "residual_pct": 100.0 * residual / scale,
            "feed_kg_h": feed * comp.mw, "product_kg_h": product * comp.mw,
            "generation_kg_h": gen * comp.mw,
            "status": "CLOSED" if abs(residual) <= 1e-7 * scale + 1e-9 else "OPEN",
        })
    return pd.DataFrame(rows)


def element_balance_table(
    feed_streams: Sequence[Stream],
    product_streams: Sequence[Stream],
    registry: ComponentRegistry,
) -> pd.DataFrame:
    """Elemental balances over all characterized components in feed/products."""
    elements = sorted({el for comp in registry.values() for el in comp.elements})
    rows: List[dict] = []
    for el in elements:
        f_mol = sum(s.element_kmol_h([el])[el] for s in feed_streams)
        p_mol = sum(s.element_kmol_h([el])[el] for s in product_streams)
        err = p_mol - f_mol
        scale = max(abs(f_mol), abs(p_mol), 1e-9)
        aw = ATOMIC_WEIGHTS[el]
        rows.append({
            "element": el, "feed_kmol_atoms_h": f_mol, "product_kmol_atoms_h": p_mol,
            "error_kmol_atoms_h": err, "error_pct": 100.0 * err / scale if abs(scale) > 1e-12 else 0.0,
            "feed_kg_atoms_h": f_mol * aw, "product_kg_atoms_h": p_mol * aw,
            "status": "CLOSED" if abs(err) <= 1e-7 * scale + 1e-10 else "OPEN",
        })
    return pd.DataFrame(rows)


def elemental_coverage(feed_streams: Sequence[Stream], product_streams: Sequence[Stream], registry: ComponentRegistry) -> dict:
    """Fraction of stream mass with a known elemental formula."""
    def known_mass(streams: Sequence[Stream]) -> Tuple[float, float, List[str]]:
        total = known = 0.0
        missing: set[str] = set()
        for s in streams:
            for k, n in s.moles_kmol_h.items():
                m = n * registry.mw(k)
                if m <= 0:
                    continue
                total += m
                if registry[k].elements:
                    known += m
                else:
                    missing.add(k)
        return total, known, sorted(missing)

    fin, fknown, fmiss = known_mass(feed_streams)
    pout, pknown, pmiss = known_mass(product_streams)
    return {
        "feed_mass_kg_h": fin, "feed_characterized_mass_kg_h": fknown,
        "feed_coverage_pct": 100.0 * fknown / fin if fin > 0 else 100.0,
        "product_mass_kg_h": pout, "product_characterized_mass_kg_h": pknown,
        "product_coverage_pct": 100.0 * pknown / pout if pout > 0 else 100.0,
        "components_without_formula_feed": fmiss, "components_without_formula_product": pmiss,
        "complete": fin > 0 and abs(fknown - fin) < 1e-6 * fin and abs(pknown - pout) < 1e-6 * pout,
    }
