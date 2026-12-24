"""Phosphorus (P2O5-equivalent) loss accounting and recovery."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import List


@dataclass
class LossResult:
    feed_p2o5_kg_h: float
    feed_p2o5_from_apatite_kg_h: float
    unattacked_p2o5_kg_h: float
    cocrystallized_p2o5_kg_h: float
    water_soluble_p2o5_kg_h: float
    other_p2o5_loss_kg_h: float
    total_loss_p2o5_kg_h: float
    product_p2o5_in_filter_acid_kg_h: float
    h3po4_in_filter_acid_kg_h: float
    recovery_pct: float
    unattacked_loss_pct_feed: float
    cocrystallized_loss_pct_feed: float
    water_soluble_loss_pct_feed: float
    other_loss_pct_feed: float
    total_loss_pct_feed: float
    cocrystallized_loss_pct_of_attacked: float
    p2o5_in_final_cake_kg_h: float
    p2o5_wt_pct_of_wet_cake: float
    p2o5_wt_pct_of_dry_cake: float
    water_soluble_p2o5_wt_pct_of_dry_cake: float
    conservation_error_kg_h: float
    conservation_error_pct_feed: float
    notes: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def compute_loss_summary(
    feed_p2o5_kg_h: float,
    feed_p2o5_from_apatite_kg_h: float,
    attacked_p2o5_kg_h: float,
    unattacked_p2o5_kg_h: float,
    cocrystallized_p2o5_kg_h: float,
    water_soluble_p2o5_kg_h: float,
    product_p2o5_kg_h: float,
    h3po4_product_kg_h: float,
    final_cake_mass_kg_h: float,
    dry_solids_mass_kg_h: float,
    other_p2o5_in_final_cake_kg_h: float = 0.0,
) -> LossResult:
    """Account for P2O5 around three modelled losses plus any other P-bearing solids.

    Unattacked, co-crystallized and water-soluble losses are calculated
    independently from the reactor, solid and wash models.  ``other_p2o5_in_final_cake``
    is P2O5 carried by other P-bearing solids actually present in the final cake.
    The conservation residual is computed independently (it is not forced to
    zero by a plug term) and reported.
    """
    notes: List[str] = []
    other_loss = max(0.0, float(other_p2o5_in_final_cake_kg_h))
    if other_loss > 1e-9:
        notes.append(
            "Other P2O5 in final cake is non-zero: P-bearing feed components other than fluorapatite/H3PO4 are not "
            "recovered by the built-in reaction network and leave with the cake."
        )
    total_loss = unattacked_p2o5_kg_h + cocrystallized_p2o5_kg_h + water_soluble_p2o5_kg_h + other_loss
    recovery = 100.0 * product_p2o5_kg_h / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else float("nan")
    cake_p2o5 = unattacked_p2o5_kg_h + cocrystallized_p2o5_kg_h + water_soluble_p2o5_kg_h + other_loss
    wet_pct = 100.0 * cake_p2o5 / final_cake_mass_kg_h if final_cake_mass_kg_h > 0 else 0.0
    dry_pct = 100.0 * cake_p2o5 / dry_solids_mass_kg_h if dry_solids_mass_kg_h > 0 else 0.0
    ws_dry_pct = 100.0 * water_soluble_p2o5_kg_h / dry_solids_mass_kg_h if dry_solids_mass_kg_h > 0 else 0.0
    conservation = product_p2o5_kg_h + total_loss - feed_p2o5_kg_h
    if abs(conservation) > 1e-6 * max(1.0, feed_p2o5_kg_h):
        notes.append(
            f"P2O5 accounting does not close: product + losses - feed = {conservation:+.4f} kg/h. "
            "Investigate before using the recovery figure."
        )
    return LossResult(
        feed_p2o5_kg_h=feed_p2o5_kg_h,
        feed_p2o5_from_apatite_kg_h=feed_p2o5_from_apatite_kg_h,
        unattacked_p2o5_kg_h=unattacked_p2o5_kg_h,
        cocrystallized_p2o5_kg_h=cocrystallized_p2o5_kg_h,
        water_soluble_p2o5_kg_h=water_soluble_p2o5_kg_h,
        other_p2o5_loss_kg_h=other_loss,
        total_loss_p2o5_kg_h=total_loss,
        product_p2o5_in_filter_acid_kg_h=product_p2o5_kg_h,
        h3po4_in_filter_acid_kg_h=h3po4_product_kg_h,
        recovery_pct=recovery,
        unattacked_loss_pct_feed=100.0 * unattacked_p2o5_kg_h / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        cocrystallized_loss_pct_feed=100.0 * cocrystallized_p2o5_kg_h / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        water_soluble_loss_pct_feed=100.0 * water_soluble_p2o5_kg_h / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        other_loss_pct_feed=100.0 * other_loss / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        total_loss_pct_feed=100.0 * total_loss / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        cocrystallized_loss_pct_of_attacked=100.0 * cocrystallized_p2o5_kg_h / attacked_p2o5_kg_h if attacked_p2o5_kg_h > 0 else 0.0,
        p2o5_in_final_cake_kg_h=cake_p2o5,
        p2o5_wt_pct_of_wet_cake=wet_pct,
        p2o5_wt_pct_of_dry_cake=dry_pct,
        water_soluble_p2o5_wt_pct_of_dry_cake=ws_dry_pct,
        conservation_error_kg_h=conservation,
        conservation_error_pct_feed=100.0 * conservation / feed_p2o5_kg_h if feed_p2o5_kg_h > 0 else 0.0,
        notes=notes,
    )
