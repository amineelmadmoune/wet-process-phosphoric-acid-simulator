"""Countercurrent gypsum cake washing with ideal stages and internal recycle."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Mapping, Optional, Sequence

import numpy as np


def ideal_stage_solute_remaining_fraction(R: float, n_stages: float) -> float:
    """Fraction of a solute in feed cake liquor remaining after N ideal stages.

    f = (R - 1) / (R^(N+1) - 1), with the continuous limit f = 1/(N+1) at R = 1.
    R = wash liquid flow / retained cake liquor flow (both total liquid).
    ``n_stages`` may be fractional only when used as the documented stage-efficiency shortcut.
    """
    R = float(R)
    n = float(n_stages)
    if n <= 0:
        raise ValueError("Number of stages must be > 0.")
    if R < 0:
        raise ValueError("Wash ratio must be >= 0.")
    if abs(R - 1.0) < 1e-9:
        return 1.0 / (n + 1.0)
    return (R - 1.0) / (R ** (n + 1.0) - 1.0)


@dataclass
class WashStageResult:
    liquid_feed_kg_h: float
    wash_liquid_kg_h: float
    wash_ratio: float
    stages_configured: int
    stage_efficiency: float
    effective_stages: float
    feed_liquor_composition: Dict[str, float]
    wash_liquor_composition: Dict[str, float]
    recycle_liquor_composition: Dict[str, float]
    final_cake_liquor_composition: Dict[str, float]
    stage_profiles_kg_h: List[Dict[str, float]] = field(default_factory=list)
    ideal_solute_remaining_fraction: float = 0.0
    notes: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def _solve_integer_stages(
    L: float, W: float, feed_comp: Mapping[str, float], wash_comp: Mapping[str, float], n: int,
    components: Sequence[str],
) -> tuple[Dict[str, float], Dict[str, float], List[Dict[str, float]]]:
    """Solve N ideal countercurrent stages for all liquid components.

    Stage 1 contacts fresh cake liquor; stage N contacts fresh wash.  Both liquid
    outlets of an ideal stage have the same composition y_i:
        L*y_{i-1} + W*y_{i+1} = (L + W)*y_i,  y_0 = feed, y_{N+1} = wash.
    """
    y0 = np.array([float(feed_comp.get(k, 0.0)) for k in components], dtype=float)
    yw = np.array([float(wash_comp.get(k, 0.0)) for k in components], dtype=float)
    if n <= 0:
        raise ValueError("n must be >= 1")
    if W <= 1e-15:
        prof = [y0.copy() for _ in range(n)]
        d = {k: float(y0[i]) for i, k in enumerate(components)}
        return d, d, [{k: float(v[i]) for i, k in enumerate(components)} for v in prof]
    A = np.zeros((n, n), dtype=float)
    rhs = np.zeros((n, len(components)), dtype=float)
    for i in range(n):
        A[i, i] = L + W
        if i > 0:
            A[i, i - 1] = -L
        else:
            rhs[i, :] += L * y0
        if i < n - 1:
            A[i, i + 1] = -W
        else:
            rhs[i, :] += W * yw
    Y = np.linalg.solve(A, rhs)  # shape (n, n_components)
    y_recycle = {k: float(Y[0, j]) for j, k in enumerate(components)}
    y_final = {k: float(Y[-1, j]) for j, k in enumerate(components)}
    profiles = [{k: float(Y[i, j]) for j, k in enumerate(components)} for i in range(n)]
    return y_recycle, y_final, profiles


def solve_countercurrent_wash(
    liquid_feed_kg_h: float,
    wash_liquid_kg_h: float,
    feed_liquor_composition: Mapping[str, float],
    wash_liquor_composition: Mapping[str, float],
    stages: int,
    stage_efficiency: float = 1.0,
    liquid_components: Optional[Sequence[str]] = None,
) -> WashStageResult:
    """Solve the countercurrent wash and return recycle and final cake-liquor compositions.

    ``stage_efficiency`` < 1 is implemented as the explicit shortcut
    N_eff = stage_efficiency * N, interpolating linearly between the two
    bracketing integer ideal-stage solutions.  It is not a Murphree-efficiency
    or mass-transfer model.  Efficiency = 1 gives the exact ideal-stage model.
    """
    L = float(liquid_feed_kg_h)
    W = float(wash_liquid_kg_h)
    if L < 0 or W < 0:
        raise ValueError("Liquid feed and wash flow must be non-negative.")
    if stages < 1 or int(stages) != stages:
        raise ValueError("stages must be a positive integer.")
    n = int(stages)
    eta = float(stage_efficiency)
    if not (0.0 < eta <= 1.0):
        raise ValueError("stage_efficiency must be in (0, 1].")
    keys = list(liquid_components) if liquid_components is not None else sorted(set(feed_liquor_composition) | set(wash_liquor_composition))
    notes: List[str] = []
    if L <= 1e-12:
        # No retained liquor: nothing to wash; recycle is simply fresh wash composition.
        final = {k: float(wash_liquor_composition.get(k, 0.0)) for k in keys}
        recycle = dict(final)
        notes.append("No retained cake liquor (L = 0); wash has no solute to remove.")
        return WashStageResult(0.0, W, 0.0, n, eta, eta * n, dict(feed_liquor_composition), dict(wash_liquor_composition),
                               recycle, final, [], 0.0, notes)

    n_eff = n * eta
    n_lo = int(math.floor(n_eff + 1e-12))
    n_hi = int(math.ceil(n_eff - 1e-12))
    if n_lo == n_hi or abs(n_eff - round(n_eff)) < 1e-10:
        rec, final, profiles = _solve_integer_stages(L, W, feed_liquor_composition, wash_liquor_composition, max(1, n_hi), keys)
        profiles_out = profiles if abs(eta - 1.0) < 1e-10 else []
        if abs(eta - 1.0) >= 1e-10:
            notes.append(
                "Stage efficiency < 1 uses the shortcut N_eff = eta*N; profiles are shown only for exact integer N_eff."
            )
    else:
        rec0, fin0, _ = _solve_integer_stages(L, W, feed_liquor_composition, wash_liquor_composition, max(1, n_lo), keys)
        rec1, fin1, _ = _solve_integer_stages(L, W, feed_liquor_composition, wash_liquor_composition, max(1, n_hi), keys)
        b = n_eff - n_lo
        rec = {k: (1.0 - b) * rec0[k] + b * rec1[k] for k in keys}
        final = {k: (1.0 - b) * fin0[k] + b * fin1[k] for k in keys}
        profiles_out = []
        notes.append(
            f"Stage efficiency {eta:g} < 1 uses the shortcut N_eff = eta*N = {n_eff:.3f}; recycle and final "
            "compositions are linearly interpolated between the two bracketing integer ideal-stage solutions. "
            "This is not a rigorous stage-efficiency model."
        )
    R = W / L
    f = ideal_stage_solute_remaining_fraction(R, n_eff) if R > 0 else 1.0
    return WashStageResult(
        liquid_feed_kg_h=L, wash_liquid_kg_h=W, wash_ratio=R, stages_configured=n, stage_efficiency=eta,
        effective_stages=n_eff, feed_liquor_composition=dict(feed_liquor_composition),
        wash_liquor_composition=dict(wash_liquor_composition), recycle_liquor_composition=rec,
        final_cake_liquor_composition=final, stage_profiles_kg_h=profiles_out,
        ideal_solute_remaining_fraction=f, notes=notes,
    )
