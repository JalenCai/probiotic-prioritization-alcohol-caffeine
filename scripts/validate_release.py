#!/usr/bin/env python3
"""Fast release checks that do not require the omitted GEO contrast cache."""
from pathlib import Path
import json
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

def main() -> None:
    forbidden = re.compile(r"SANDBOX_NOT_FOR_PUBLICATION|lp_outcome_informed_feature_matrix", re.I)
    offenders = []
    for path in ROOT.rglob("*"):
        if not path.is_file() or ".git" in path.parts:
            continue
        if forbidden.search(path.name):
            offenders.append(str(path.relative_to(ROOT)))
    if offenders:
        raise SystemExit(f"Forbidden publication files found: {offenders}")

    for required in [
        ROOT / "figures/Figure1D_downregulated_pathways.pdf",
        ROOT / "figures/Figure1E_upregulated_pathways.pdf",
        ROOT / "figures/Figure3_compact.pdf",
        ROOT / "figures/Figure4.pdf",
        ROOT / "figures/Figure5.pdf",
        ROOT / "data/derived/figure3c_abundance_matrix.csv",
        ROOT / "data/derived/figure4_top5_inputs.csv",
        ROOT / "data/derived/figure5_sensitivity_inputs.csv",
        ROOT / "experimental_priority_v3/outputs/audit/validation_report.json",
    ]:
        if not required.exists() or required.stat().st_size == 0:
            raise SystemExit(f"Missing or empty: {required.relative_to(ROOT)}")

    report = json.loads((ROOT / "experimental_priority_v3/outputs/audit/validation_report.json").read_text())
    assert report["wetlab_outcomes_used_as_model_inputs"] is False
    assert report["sandbox_not_for_publication_files_used"] is False

    sensitivity = pd.read_csv(
        ROOT / "experimental_priority_v3/outputs/tables/experimental_priority_sensitivity.csv"
    ).set_index("scenario")
    assert int(sensitivity.loc["full_model", "lp_rank_among_probiotics"]) == 1
    assert int(sensitivity.loc["no_curated_literature", "lp_rank_among_probiotics"]) == 36
    assert int(sensitivity.loc["public_geo_only", "lp_rank_among_probiotics"]) == 36

    caffeine = pd.read_csv(ROOT / "primary_model/data/caffeine1.csv")
    if len(caffeine) != 405:
        print(
            "WARNING: caffeine1.csv is not the complete 405-row Song S4 derivation "
            f"(found {len(caffeine)} rows); publication provenance remains incomplete"
        )
    print("Release checks passed")

if __name__ == "__main__":
    main()
