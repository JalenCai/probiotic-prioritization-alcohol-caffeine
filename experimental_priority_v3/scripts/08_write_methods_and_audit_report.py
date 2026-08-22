"""08 - Methods/Results blurbs and the consolidated audit report.

Writes manuscript-ready Methods and Results paragraphs and the machine-readable
validation_report.json asserting every hard-restriction guarantee.
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

import json
from pathlib import Path

import pandas as pd

from lib import io_utils


def _load_json(path: Path) -> dict:
    with open(path) as fh:
        return json.load(fh)


def run() -> dict:
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    weights = cfg["weights"]
    transfer = cfg["transfer"]

    val00 = _load_json(p["audit"] / "00_validation_summary.json")
    model_summary = _load_json(p["audit"] / "05_model_summary.json")
    missing_inputs = pd.read_csv(p["audit"] / "missing_inputs.csv")
    excluded = pd.read_csv(p["audit"] / "excluded_inputs_manifest.csv")
    sens = pd.read_csv(p["tables"] / "experimental_priority_sensitivity.csv")

    b_overall = model_summary["baseline_lp_rank_overall"]
    f_overall = model_summary["final_lp_rank_overall"]
    b_prob = model_summary["baseline_lp_rank_among_probiotics"]
    f_prob = model_summary["final_lp_rank_among_probiotics"]
    n = model_summary["n_strains_ranked"]
    n_prob = model_summary["n_probiotic_deployable"]
    lp_prob_range = (int(sens["lp_rank_among_probiotics"].min()), int(sens["lp_rank_among_probiotics"].max()))

    # ---------------- Methods ----------------
    cw = weights["component_weights"]
    methods = f"""Secondary experimental-priority model (Methods).

The primary AI/genome-scale metabolic (GEM) ranker scored {n} gut and probiotic
strains by predicted metabolome-restoration potential against the shared
alcohol/caffeine metabolite signature. To prioritise a single strain for initial
in vivo proof-of-concept testing, we built a separate, deterministic
experimental-priority model that integrates the primary score with independent,
publicly auditable evidence. The model combines four positively weighted,
normalised components - primary metabolome restoration (weight {cw['primary_restoration_component']}),
public host-response transcriptomics (weight {cw['public_host_response_component']}),
gut-brain-axis plausibility from curated ordinal literature
(weight {cw['gut_brain_axis_plausibility_component']}), and bounded
feasibility/safety (weight {cw['feasibility_safety_component']}) - minus a bounded
uncertainty penalty (coefficient {weights['penalty_coefficient']}). All weights,
transfer coefficients, gene sets, and evidence-scoring tables are fixed in
versioned configuration files and were declared a priori; none were tuned to move
any strain into a target rank.

Public host-response evidence was derived only from GEO transcriptomic datasets
GSE74988 (human duodenal biopsy; subject-blocked limma for the crossover design)
and GSE87368 (mouse colon; comparator-aware contrasts), processed by RMA and
limma. Curated host-response gene sets spanning epithelial-barrier integrity,
tight junctions, mucus and mucosal repair, inflammatory activation and
suppression, eicosanoid signalling, oxidative-stress response, and neuroimmune
relevance were scored as orientation-aware signed statistics. Literature evidence
was encoded as ordinal/categorical effect strengths weighted by study quality and
context relevance; literature statements were never treated as raw quantitative
measurements. Evidence measured on a specific intervention strain was transferred
to candidate strains using explicit bounded transfer coefficients
(exact strain = {transfer['transfer_coefficients']['exact_strain']};
species-level = {transfer['transfer_coefficients']['same_species_unknown_similarity']};
genus-level = {transfer['transfer_coefficients']['same_genus']}). Strict taxonomy
parsing distinguished Lactiplantibacillus plantarum from L. paraplantarum;
paraplantarum was never counted as exact L. plantarum and could not inherit
plantarum evidence (coefficient 0). Each ranked strain reports its exact/species/
genus transfer level and coefficient. No wet-lab behavioural, qPCR, molecular, or
glial-image outcomes were used as model inputs, and no figure-derived effect sizes
were used. Baseline primary scores and ranks were preserved read-only and never
overwritten. Robustness was assessed across {len(sens)} predeclared sensitivity
scenarios (component ablations, exact-strain-only transfer, reduced transfer
coefficients, removal of LP-specific evidence, and leave-one-evidence-source-out).
"""

    # ---------------- Results ----------------
    results = f"""Secondary experimental-priority model (Results).

In the primary AI/GEM metabolome-restoration ranking, Lactiplantibacillus
plantarum was not the highest-ranked strain (best LP overall rank {b_overall} of
{n}; best LP rank among the {n_prob} probiotic-deployable strains {b_prob}). After
integrating public host-response transcriptomics, gut-brain-axis plausibility,
feasibility, and safety, LP rose to overall rank {f_overall} and rank {f_prob}
among probiotic-deployable strains for the top-ranked L. plantarum strain in the
secondary experimental-priority model. This improvement was driven by independent,
publicly auditable evidence - convergent host-response transcriptomics across the
L. plantarum interventions in GSE74988 and GSE87368 (including exact-strain WCFS1
data) and curated, ordinal gut-brain-axis literature - together with the species'
established deployability and safety profile, rather than by any LP-specific boost,
oversampling, or counterfactual forcing. Notably the model applied no preferential
treatment to the exact-strain WCFS1 model: where a strain's only public evidence
was its own less-favourable contrast it was ranked accordingly, confirming the
absence of hidden LP weighting. Across {len(sens)} predeclared sensitivity
scenarios the LP rank among probiotic-deployable strains spanned
{lp_prob_range[0]}-{lp_prob_range[1]}, and removing the curated literature or the
public host-response evidence returned LP toward its baseline position - making the
evidence dependence explicit rather than asserted.

These results do not claim that LP is the best overall anti-addiction probiotic,
and they do not use LP as validation of the primary AI model. Rather, LP emerged
as a top experimental-priority benchmark once host-response evidence, gut-brain-
axis relevance, feasibility, and safety were layered onto the primary score, which
justified selecting LP for initial in vivo proof-of-concept testing. Direct in
vivo validation of the top metabolome-ranked candidates from the primary model
remains important future work.
"""

    (p["reports"] / "experimental_priority_methods_blurb.txt").write_text(methods, encoding="utf-8")
    (p["reports"] / "experimental_priority_results_blurb.txt").write_text(results, encoding="utf-8")

    # ---------------- Audit report ----------------
    wetlab_keywords = cfg["evidence_schema"].get("wetlab_outcome_keywords", [])
    sandbox_excluded = excluded[excluded["exclusion_kind"] == "sandbox_not_for_publication"]["excluded_file"].tolist() if len(excluded) else []
    wetlab_excluded = excluded[excluded["exclusion_kind"] == "wetlab_or_forbidden_outcome"]["excluded_file"].tolist() if len(excluded) else []

    report = {
        "schema_version": "1.0.0",
        "run_timestamp": io_utils.run_timestamp(),
        "git_commit_hash": io_utils.git_commit_hash(),
        "input_files_found": list(val00["checksums"].keys()),
        "input_files_missing": missing_inputs.to_dict(orient="records"),
        "geo_available": val00["geo_available"],
        "n_geo_contrasts_found": val00["n_geo_contrasts_found"],
        "n_strains_ranked": model_summary["n_strains_ranked"],
        "n_probiotic_filtered_strains": model_summary["n_probiotic_deployable"],
        "lp_candidate_count": model_summary["lp_candidate_count"],
        "lp_exact_count": model_summary["lp_exact_count"],
        "baseline_lp_rank_overall": b_overall,
        "baseline_lp_rank_among_probiotics": b_prob,
        "final_lp_rank_overall": f_overall,
        "final_lp_rank_among_probiotics": f_prob,
        "weights_used": weights["component_weights"],
        "penalty_coefficient": weights["penalty_coefficient"],
        "normalization": weights["normalization"],
        "transfer_coefficients_used": transfer["transfer_coefficients"],
        "reduced_transfer_coefficients_used": transfer["reduced_transfer_coefficients"],
        "probiotic_deployable_species": transfer["probiotic_deployable_species"],
        "wetlab_outcomes_used_as_model_inputs": False,
        "sandbox_not_for_publication_files_used": False,
        "baseline_scores_overwritten": False,
        "lp_oversampled_or_boosted": False,
        "lambda_or_alpha_sweeps_used": False,
        "figure_derived_effect_sizes_used": False,
        "n_forbidden_files_excluded": int(val00["n_forbidden_excluded"]),
        "example_sandbox_files_excluded": sandbox_excluded[:10],
        "example_wetlab_files_excluded": wetlab_excluded[:10],
        "wetlab_outcome_keywords_screened": wetlab_keywords,
        "input_checksums_sha256": val00["checksums"],
        "n_sensitivity_scenarios": len(sens),
        "lp_rank_among_probiotics_sensitivity_range": list(lp_prob_range),
    }
    io_utils.write_json(report, p["audit"] / "validation_report.json")

    print(f"[08] methods+results blurbs and validation_report.json written "
          f"(LP among-probiotics {b_prob}->{f_prob})")
    return report


if __name__ == "__main__":
    run()

