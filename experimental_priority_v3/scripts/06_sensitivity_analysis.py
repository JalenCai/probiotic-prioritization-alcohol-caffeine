"""06 - Sensitivity analysis of the secondary experimental-priority model.

Re-runs the model under predeclared scenarios and records how the LP rank and
the top probiotic candidate respond. Recompute scenarios (transfer rules,
evidence-source exclusions) rebuild the feature matrix from scratch; component
scenarios toggle component weights. NONE of these scenarios search for a boost
that pushes LP into the top five.
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

import importlib.util
from pathlib import Path

import pandas as pd

from lib import io_utils, features, model
from lib.features import BuildParams
from lib.model import Scenario, COMPONENTS


def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _lp_metrics(scored: pd.DataFrame) -> dict:
    lp = scored[scored["is_lp_exact"]]
    prob = scored[scored["is_probiotic_deployable"]].sort_values("experimental_priority_rank_overall")
    top_prob = prob.iloc[0] if len(prob) else None
    return {
        "lp_rank_overall": int(lp["experimental_priority_rank_overall"].min()) if len(lp) else None,
        "lp_rank_among_probiotics": int(lp["experimental_priority_rank_among_probiotics"].dropna().min()) if len(lp) else None,
        "top_probiotic_model_id": str(top_prob["model_id"]) if top_prob is not None else None,
        "top_probiotic_taxon": str(top_prob["normalized_taxon"]) if top_prob is not None else None,
        "lp_in_top5_probiotics": (int(lp["experimental_priority_rank_among_probiotics"].dropna().min()) <= 5) if len(lp) else False,
    }


def run() -> pd.DataFrame:
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    weights_cfg = cfg["weights"]
    coeff_full = cfg["transfer"]["transfer_coefficients"]
    coeff_reduced = cfg["transfer"]["reduced_transfer_coefficients"]

    s01 = _load_module(p["root"] / "scripts" / "01_load_primary_ranker_outputs.py", "s01")
    s03 = _load_module(p["root"] / "scripts" / "03_geo_gene_set_scoring.py", "s03")
    loaded = s01.load()
    geo = s03.run()
    primary = loaded["primary"]
    translational = loaded["translational"]
    gene_set_scores = geo["gene_set_scores"]
    manifest = io_utils.read_csv(p["literature"] / "strain_evidence_manifest.csv")

    def build(params: BuildParams) -> pd.DataFrame:
        return features.build_feature_matrix(primary, manifest, gene_set_scores, cfg, params)

    def score(feat: pd.DataFrame, scenario: Scenario) -> pd.DataFrame:
        s = model.score(feat, weights_cfg, scenario)
        return model.attach_baseline(s, primary, translational)

    full_params = BuildParams(coeff_table=coeff_full)
    full_feat = build(full_params)

    rows = []

    def record(name, desc, scored, scenario_type):
        m = _lp_metrics(scored)
        rows.append({"scenario": name, "scenario_type": scenario_type, "description": desc, **m})

    # 1. full model
    record("full_model", "All components, full transfer rules",
           score(full_feat, Scenario("full")), "reference")

    # 2. no curated literature (drop gut-brain-axis literature component)
    sc = Scenario("no_literature",
                  enabled_components=[c for c in COMPONENTS if c != "gut_brain_axis_plausibility_component"])
    record("no_curated_literature", "Gut-brain-axis literature component disabled",
           score(full_feat, sc), "component_toggle")

    # 3. public GEO only (primary + public host response)
    sc = Scenario("public_geo_only",
                  enabled_components=["primary_restoration_component", "public_host_response_component"])
    record("public_geo_only", "Only primary restoration + public GEO host response",
           score(full_feat, sc), "component_toggle")

    # 4. no feasibility/safety
    sc = Scenario("no_feasibility",
                  enabled_components=[c for c in COMPONENTS if c != "feasibility_safety_component"])
    record("no_feasibility_safety", "Feasibility/safety component disabled",
           score(full_feat, sc), "component_toggle")

    # 5. no species-level transfer (exact-strain evidence only)
    feat_exact = build(BuildParams(coeff_table=coeff_full, exact_only=True))
    record("no_species_level_transfer", "Only exact/close-strain evidence transfer",
           score(feat_exact, Scenario("full")), "recompute")

    # 6. reduced transfer coefficients
    feat_reduced = build(BuildParams(coeff_table=coeff_reduced))
    record("reduced_transfer_coefficients", "Reduced cross-strain transfer coefficients",
           score(feat_reduced, Scenario("full")), "recompute")

    # 7. primary restoration only
    sc = Scenario("primary_only",
                  enabled_components=["primary_restoration_component"], use_penalty=False)
    record("primary_restoration_only", "Primary metabolome-restoration component only",
           score(full_feat, sc), "component_toggle")

    # 8. no LP-specific evidence fields
    feat_nolp = build(BuildParams(coeff_table=coeff_full, exclude_lp_specific=True))
    record("no_lp_specific_evidence", "LP-specific GEO + literature evidence removed",
           score(feat_nolp, Scenario("full")), "recompute")

    # 9. leave-one-evidence-source-out (GEO datasets + each curated-literature source)
    for ds in ["GSE74988", "GSE87368"]:
        feat = build(BuildParams(coeff_table=coeff_full, exclude_datasets=[ds]))
        record(f"leave_out_geo_{ds}", f"Public GEO dataset {ds} removed",
               score(feat, Scenario("full")), "leave_one_out")
    curated = manifest[manifest["source_type"].astype(str) == "curated_literature"]
    lit_sources = sorted(curated["source_id"].dropna().astype(str).unique())
    for sid in lit_sources:
        feat = build(BuildParams(coeff_table=coeff_full, exclude_source_ids=[sid]))
        record(f"leave_out_lit_{sid}", f"Curated literature source {sid} removed",
               score(feat, Scenario("full")), "leave_one_out")

    out = pd.DataFrame(rows)
    io_utils.write_csv(out, p["tables"] / "experimental_priority_sensitivity.csv")
    print(f"[06] sensitivity scenarios={len(out)} "
          f"(LP overall rank range {out['lp_rank_overall'].min()}-{out['lp_rank_overall'].max()})")
    return out


if __name__ == "__main__":
    run()

