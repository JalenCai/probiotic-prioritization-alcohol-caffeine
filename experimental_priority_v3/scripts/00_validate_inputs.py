"""00 - Validate inputs and enforce hard exclusions.

* Confirms required staged inputs exist; missing ones -> outputs/audit/missing_inputs.csv
* Scans the parent project + sandboxes for forbidden inputs (wet-lab outcomes,
  SANDBOX_NOT_FOR_PUBLICATION, counterfactual LP-forcing, figure effect sizes)
  and records them in the excluded-inputs manifest. NONE are read by the model.
* Computes sha256 checksums of key staged inputs for the audit report.
"""
from __future__ import annotations

import _bootstrap  # noqa: F401
from pathlib import Path

import pandas as pd

from lib import io_utils

REQUIRED_PRIMARY = [
    "primary_ranker_scores.csv",
    "translational_priority_ranking.csv",
    "lp_rank_summary.csv",
    "mechanistic_restorative_scores.csv",
]
REQUIRED_LITERATURE = ["strain_evidence_manifest.csv"]
# GEO contrasts are optional: if absent we record missing-data, never fabricate.
OPTIONAL_GEO_GLOB = "GSE*_limma_*_vs_*.csv"


def _is_forbidden(name: str, schema: dict) -> tuple[bool, str]:
    lower = name.lower()
    for sub in schema.get("forbidden_filename_substrings", []):
        if sub.lower() in lower:
            return True, f"forbidden_filename_substring:{sub}"
    for kw in schema.get("wetlab_outcome_keywords", []):
        if kw.lower() in lower:
            return True, f"wetlab_outcome_keyword:{kw}"
    return False, ""


def main() -> dict:
    io_utils.ensure_output_dirs()
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    schema = cfg["evidence_schema"]

    # ---- required inputs ----
    missing = []
    found = []
    for fn in REQUIRED_PRIMARY:
        path = p["primary"] / fn
        (found if path.exists() else missing).append(("primary", fn, str(path)))
    for fn in REQUIRED_LITERATURE:
        path = p["literature"] / fn
        (found if path.exists() else missing).append(("literature", fn, str(path)))

    geo_files = sorted(p["geo_cache"].glob(OPTIONAL_GEO_GLOB))
    if geo_files:
        for g in geo_files:
            found.append(("public_transcriptomics", g.name, str(g)))
    else:
        missing.append(("public_transcriptomics", OPTIONAL_GEO_GLOB,
                        "NO GEO contrasts cached - public host-response will be recorded as missing, not fabricated"))

    missing_df = pd.DataFrame(missing, columns=["category", "expected_file", "note"])
    io_utils.write_csv(missing_df, p["audit"] / "missing_inputs.csv")

    # ---- scan for forbidden inputs across the project + sandboxes ----
    project_root = p["root"].parent
    excluded_rows = []
    scan_dirs = [
        project_root,
        project_root / "lp_top5_counterfactual_sandbox",
        project_root / "lp_evidence_enrichment_sandbox",
    ]
    seen = set()
    for d in scan_dirs:
        if not d.exists():
            continue
        for path in d.rglob("*"):
            if not path.is_file():
                continue
            # never flag our own publication outputs
            try:
                path.relative_to(p["root"])
                continue
            except ValueError:
                pass
            forbidden, reason = _is_forbidden(path.name, schema)
            if forbidden and path.name not in seen:
                seen.add(path.name)
                kind = "sandbox_not_for_publication" if "SANDBOX" in path.name.upper() or "COUNTERFACTUAL" in path.name.upper() else "wetlab_or_forbidden_outcome"
                excluded_rows.append({
                    "excluded_file": path.name,
                    "location": str(path.parent),
                    "exclusion_reason": reason,
                    "exclusion_kind": kind,
                    "used_as_model_input": False,
                })
    excluded_df = pd.DataFrame(excluded_rows).sort_values("excluded_file") if excluded_rows else pd.DataFrame(
        columns=["excluded_file", "location", "exclusion_reason", "exclusion_kind", "used_as_model_input"])
    io_utils.write_csv(excluded_df, p["audit"] / "excluded_inputs_manifest.csv")
    io_utils.write_csv(excluded_df, p["data_manifest"] / "excluded_inputs_manifest.csv")

    # ---- checksums of key staged inputs ----
    checksums = {}
    for cat, fn, path in found:
        pp = Path(path)
        if pp.exists():
            checksums[fn] = io_utils.sha256_file(pp)

    summary = {
        "n_required_found": len([f for f in found if f[0] in ("primary", "literature")]),
        "n_required_missing": len([m for m in missing if m[0] in ("primary", "literature")]),
        "n_geo_contrasts_found": len(geo_files),
        "geo_available": bool(geo_files),
        "n_forbidden_excluded": len(excluded_df),
        "checksums": checksums,
    }
    io_utils.write_json(summary, p["audit"] / "00_validation_summary.json")

    print(f"[00] required found={summary['n_required_found']} missing={summary['n_required_missing']} "
          f"geo_contrasts={summary['n_geo_contrasts_found']} forbidden_excluded={summary['n_forbidden_excluded']}")
    if summary["n_required_missing"]:
        print("[00] WARNING: required inputs missing (see outputs/audit/missing_inputs.csv)")
    return summary


if __name__ == "__main__":
    main()

