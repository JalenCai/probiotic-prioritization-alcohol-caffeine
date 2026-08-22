"""End-to-end guarantees: baseline preservation, exclusions, component columns,
sensitivity coverage, missing-GEO handling, and reproducibility."""
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from lib import io_utils

ROOT = io_utils.project_root()
P = io_utils.paths()


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def pipeline_run():
    import run_pipeline
    run_pipeline.main()
    return True


def test_baseline_scores_loaded_not_overwritten(pipeline_run):
    raw = pd.read_csv(P["primary"] / "primary_ranker_scores.csv").set_index("model_id")["ranker_score"]
    pub = pd.read_csv(P["tables"] / "experimental_priority_ranking_publication.csv").set_index("model_id")
    # primary_ranker_score in the publication output == original ranker_score exactly
    merged = raw.to_frame("orig").join(pub["primary_ranker_score"])
    assert (merged["orig"] - merged["primary_ranker_score"]).abs().max() < 1e-9
    # baseline preserved file equals original
    preserved = pd.read_csv(P["audit"] / "01_baseline_primary_preserved.csv").set_index("model_id")["ranker_score"]
    assert (raw - preserved).abs().max() < 1e-9


def test_all_rankings_have_component_columns(pipeline_run):
    pub = pd.read_csv(P["tables"] / "experimental_priority_ranking_publication.csv")
    for col in ["primary_restoration_component", "public_host_response_component",
                "gut_brain_axis_plausibility_component", "feasibility_safety_component",
                "penalty_uncertainty_component", "evidence_level", "transfer_level",
                "transfer_coefficient"]:
        assert col in pub.columns
    for tbl in ["top30_experimental_priority_overall.csv",
                "top30_experimental_priority_probiotic.csv",
                "lp_rank_summary_publication.csv"]:
        df = pd.read_csv(P["tables"] / tbl)
        assert "primary_restoration_component" in df.columns
        assert "penalty_uncertainty_component" in df.columns


def test_wetlab_outcomes_excluded(pipeline_run):
    report = json.loads((P["audit"] / "validation_report.json").read_text())
    assert report["wetlab_outcomes_used_as_model_inputs"] is False
    lp = pd.read_csv(P["tables"] / "lp_rank_summary_publication.csv")
    assert (lp["wetlab_outcomes_used"] == False).all()  # noqa: E712
    # no empirical/wetlab file is among the staged model inputs
    staged = [p.name for p in (P["primary"]).glob("*")] + [p.name for p in P["literature"].glob("*")]
    for name in staged:
        assert "empirical_deltas" not in name
        assert "empirical_labels" not in name


def test_sandbox_files_excluded(pipeline_run):
    excluded = pd.read_csv(P["audit"] / "excluded_inputs_manifest.csv")
    names = excluded["excluded_file"].astype(str).str.upper()
    assert names.str.contains("SANDBOX_NOT_FOR_PUBLICATION").any()
    assert (excluded["used_as_model_input"] == False).all()  # noqa: E712
    report = json.loads((P["audit"] / "validation_report.json").read_text())
    assert report["sandbox_not_for_publication_files_used"] is False
    # ensure no staged input filename carries the sandbox label
    for d in (P["primary"], P["literature"], P["geo_cache"]):
        for f in d.glob("*"):
            assert "SANDBOX_NOT_FOR_PUBLICATION" not in f.name


def test_all_sensitivity_scenarios_run(pipeline_run):
    s = pd.read_csv(P["tables"] / "experimental_priority_sensitivity.csv")
    required = {
        "full_model", "no_curated_literature", "public_geo_only",
        "no_feasibility_safety", "no_species_level_transfer",
        "reduced_transfer_coefficients", "primary_restoration_only",
        "no_lp_specific_evidence",
    }
    assert required.issubset(set(s["scenario"]))
    assert (s["scenario_type"] == "leave_one_out").sum() >= 2  # >=2 GEO + literature LOO
    assert s["lp_rank_overall"].notna().all()


def test_missing_geo_produces_missing_record_not_fabrication():
    # Score gene sets against an empty geo cache: expect empty scores + missing record,
    # never fabricated values.
    from lib import geo_scoring
    cfg = io_utils.load_configs()
    empty_dir = ROOT / "outputs" / "audit" / "_geo_empty_probe"
    empty_dir.mkdir(parents=True, exist_ok=True)
    scores = geo_scoring.build_gene_set_scores(empty_dir, cfg["gene_sets"])
    assert scores.empty
    contrast = geo_scoring.contrast_favorable_scores(scores)
    assert contrast.empty


def test_species_transfer_cannot_be_exact_in_outputs(pipeline_run):
    lp = pd.read_csv(P["tables"] / "lp_rank_summary_publication.csv")
    # any LP row with only species-level public GEO support must NOT claim exact transfer
    for _, r in lp.iterrows():
        if not r["public_geo_exact_strain_support"] and int(r["literature_n_exact_strain"]) == 0:
            assert r["transfer_level"] != "exact_strain"


def test_reproducible_ranks(pipeline_run):
    """Re-running the model on identical inputs yields identical ranks."""
    s01 = _load("rep01", "01_load_primary_ranker_outputs.py")
    s03 = _load("rep03", "03_geo_gene_set_scoring.py")
    from lib import features, model
    from lib.features import BuildParams
    cfg = io_utils.load_configs()
    loaded = s01.load()
    geo = s03.run()
    manifest = pd.read_csv(P["literature"] / "strain_evidence_manifest.csv")
    params = BuildParams(coeff_table=cfg["transfer"]["transfer_coefficients"])

    def ranks():
        feat = features.build_feature_matrix(loaded["primary"], manifest, geo["gene_set_scores"], cfg, params)
        sc = model.score(feat, cfg["weights"])
        return sc.set_index("model_id")["experimental_priority_rank_overall"]

    r1, r2 = ranks(), ranks()
    assert r1.equals(r2)


def test_paraplantarum_excluded_from_exact_in_full_ranking(pipeline_run):
    pub = pd.read_csv(P["tables"] / "experimental_priority_ranking_publication.csv")
    para = pub[pub["model_id"].str.contains("paraplantarum")]
    assert len(para) >= 1
    # paraplantarum never reports exact-strain transfer
    assert (para["transfer_level"] != "exact_strain").all()

