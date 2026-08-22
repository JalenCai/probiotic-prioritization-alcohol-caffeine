"""05 - Score the secondary experimental-priority model and write publication tables.

Produces the primary deliverables:
  * experimental_priority_ranking_publication.csv
  * top30_experimental_priority_overall.csv
  * top30_experimental_priority_probiotic.csv
  * lp_rank_summary_publication.csv
  * experimental_priority_component_contributions.csv

Baseline primary scores/ranks are attached read-only (never overwritten).
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

import importlib.util
from pathlib import Path

import pandas as pd

from lib import io_utils, model
from lib.model import Scenario


def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _transfer_level(row) -> str:
    if bool(row["public_geo_exact_strain_support"]) or int(row["literature_n_exact_strain"]) > 0:
        return "exact_strain"
    if bool(row["public_geo_has_support"]) or int(row["literature_n_studies"]) > 0:
        return "species_level_transfer"
    if row["evidence_level"] == "genus_level_transfer":
        return "genus_level_transfer"
    return "no_transferable_evidence"


def _note(row) -> str:
    parts = []
    if row["is_paraplantarum"]:
        parts.append("paraplantarum: excluded from exact L. plantarum mapping")
    if bool(row["public_geo_exact_strain_support"]):
        parts.append("exact-strain public GEO host-response")
    elif bool(row["public_geo_has_support"]):
        parts.append("species/genus-transfer public GEO host-response")
    else:
        parts.append("no public GEO host-response support")
    if int(row["literature_n_studies"]) > 0:
        parts.append(f"curated literature n={int(row['literature_n_studies'])} (ordinal)")
    parts.append("wet-lab outcomes NOT used")
    return "; ".join(parts)


PUBLICATION_COLUMNS = [
    "model_id", "normalized_taxon", "is_probiotic_deployable",
    "primary_ranker_score", "primary_rank_overall", "primary_rank_among_probiotics",
    "experimental_priority_score", "experimental_priority_rank_overall",
    "experimental_priority_rank_among_probiotics",
    "primary_restoration_component", "public_host_response_component",
    "gut_brain_axis_plausibility_component", "feasibility_safety_component",
    "penalty_uncertainty_component",
    "evidence_level", "transfer_level", "transfer_coefficient", "notes",
]


def run() -> dict:
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    weights_cfg = cfg["weights"]

    s04 = _load_module(p["root"] / "scripts" / "04_build_experimental_priority_features.py", "s04")
    built = s04.build()
    features = built["features"]
    loaded = built["loaded"]

    scored = model.score(features, weights_cfg, Scenario("full", description="Full model"))
    scored = model.attach_baseline(scored, loaded["primary"], loaded["translational"])

    scored["transfer_level"] = scored.apply(_transfer_level, axis=1)
    scored["notes"] = scored.apply(_note, axis=1)

    pub = scored[PUBLICATION_COLUMNS].copy()
    io_utils.write_csv(pub, p["tables"] / "experimental_priority_ranking_publication.csv")

    top30_overall = pub.sort_values("experimental_priority_rank_overall").head(30)
    io_utils.write_csv(top30_overall, p["tables"] / "top30_experimental_priority_overall.csv")

    top30_prob = (
        pub[pub["is_probiotic_deployable"]]
        .sort_values("experimental_priority_rank_among_probiotics")
        .head(30)
    )
    io_utils.write_csv(top30_prob, p["tables"] / "top30_experimental_priority_probiotic.csv")

    # ---- LP rank summary (publication) ----
    lp = scored[scored["is_lp_exact"] | scored["is_paraplantarum"]].copy()
    lp_cols = PUBLICATION_COLUMNS + [
        "is_lp_exact", "is_paraplantarum", "taxonomy_confidence",
        "public_geo_exact_strain_support", "literature_n_exact_strain",
        "wetlab_outcomes_used",
    ]
    lp_out = lp[lp_cols].sort_values("experimental_priority_rank_overall")
    io_utils.write_csv(lp_out, p["tables"] / "lp_rank_summary_publication.csv")

    # ---- Component contributions for top candidates ----
    cw = weights_cfg["component_weights"]
    pen_coeff = float(weights_cfg["penalty_coefficient"])
    contrib = scored.copy()
    for comp, w in cw.items():
        contrib[f"contrib_{comp}"] = w * contrib[comp]
    contrib["contrib_penalty"] = -pen_coeff * contrib["penalty_uncertainty_component"]
    contrib_cols = (
        ["model_id", "normalized_taxon", "is_probiotic_deployable",
         "experimental_priority_score", "experimental_priority_rank_overall"]
        + [f"contrib_{c}" for c in cw] + ["contrib_penalty"]
    )
    top_contrib = pd.concat([
        contrib.sort_values("experimental_priority_rank_overall").head(30),
        contrib[contrib["is_lp_exact"] | contrib["is_paraplantarum"]],
    ]).drop_duplicates("model_id")[contrib_cols]
    io_utils.write_csv(top_contrib, p["tables"] / "experimental_priority_component_contributions.csv")

    # ---- baseline vs final LP rank (preferred LP = best-ranked exact LP) ----
    lp_exact = scored[scored["is_lp_exact"]]
    lp_summary_baseline = loaded["lp_summary"]
    baseline_lp_rank = int(lp_summary_baseline["rank_overall"].min())
    baseline_lp_prob_rank = int(lp_summary_baseline["rank_among_probiotics"].dropna().min())
    final_lp_rank = int(lp_exact["experimental_priority_rank_overall"].min())
    final_lp_prob_rank = int(lp_exact["experimental_priority_rank_among_probiotics"].dropna().min())

    summary = {
        "n_strains_ranked": len(scored),
        "n_probiotic_deployable": int(scored["is_probiotic_deployable"].sum()),
        "lp_candidate_count": int((scored["is_lp_exact"] | scored["is_paraplantarum"]).sum()),
        "lp_exact_count": int(scored["is_lp_exact"].sum()),
        "baseline_lp_rank_overall": baseline_lp_rank,
        "baseline_lp_rank_among_probiotics": baseline_lp_prob_rank,
        "final_lp_rank_overall": final_lp_rank,
        "final_lp_rank_among_probiotics": final_lp_prob_rank,
        "wetlab_outcomes_used_as_model_inputs": False,
    }
    io_utils.write_json(summary, p["audit"] / "05_model_summary.json")

    print(f"[05] ranked={summary['n_strains_ranked']} probiotic={summary['n_probiotic_deployable']} "
          f"LP overall {baseline_lp_rank}->{final_lp_rank}, "
          f"LP among-probiotics {baseline_lp_prob_rank}->{final_lp_prob_rank}")
    return {"scored": scored, "publication": pub, "summary": summary}


if __name__ == "__main__":
    run()

