"""01 - Load primary AI/GEM ranker outputs (baseline, preserved verbatim).

Reads the primary metabolome-restoration ranker score and the original
translational ranks. These baseline values are written to an interim file
UNCHANGED and are never recomputed or overwritten downstream.
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

import pandas as pd

from lib import io_utils
from lib.taxonomy import normalize_taxon, is_probiotic_deployable


def load() -> dict:
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    rules = cfg["transfer"]

    primary = io_utils.read_csv(p["primary"] / "primary_ranker_scores.csv")
    translational = io_utils.read_csv(p["primary"] / "translational_priority_ranking.csv")
    lp_summary = io_utils.read_csv(p["primary"] / "lp_rank_summary.csv")

    assert list(primary.columns[:2]) == ["model_id", "ranker_score"], "unexpected primary schema"

    # Recompute original ranks defensively to PRESERVE/verify, never overwrite:
    # the translational file already carries rank_overall / rank_among_probiotics.
    baseline = primary.copy()
    baseline["primary_rank_overall_from_score"] = (
        baseline["ranker_score"].rank(ascending=False, method="min").astype(int)
    )

    # taxonomy + deployable annotation (does not touch baseline scores)
    matches = [normalize_taxon(mid, rules) for mid in baseline["model_id"]]
    baseline["normalized_taxon"] = [m.normalized_taxon for m in matches]
    baseline["is_lp_exact"] = [m.is_lp_exact for m in matches]
    baseline["is_paraplantarum"] = [m.is_paraplantarum for m in matches]
    baseline["is_probiotic_deployable"] = [is_probiotic_deployable(m, rules) for m in matches]

    io_utils.write_csv(baseline, p["audit"] / "01_baseline_primary_preserved.csv")

    n_lp = int(baseline["is_lp_exact"].sum())
    n_para = int(baseline["is_paraplantarum"].sum())
    n_prob = int(baseline["is_probiotic_deployable"].sum())
    print(f"[01] strains={len(baseline)} probiotic_deployable={n_prob} "
          f"LP_exact={n_lp} paraplantarum={n_para}")
    return {
        "primary": primary,
        "translational": translational,
        "lp_summary": lp_summary,
        "baseline": baseline,
    }


if __name__ == "__main__":
    load()

