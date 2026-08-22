"""03 - Score host-response gene sets against cached GEO RMA/limma contrasts.

Reads the limma topTable CSVs produced by 02 (or previously cached). Computes
signed, orientation-aware gene-set scores per contrast and collapses them to a
single favorable host-response score per contrast. If no GEO contrasts are
available, writes a missing-data record and EMPTY score tables (never
fabricated values).
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

import pandas as pd

from lib import io_utils, geo_scoring


def run() -> dict:
    p = io_utils.paths()
    cfg = io_utils.load_configs()
    gene_sets_cfg = cfg["gene_sets"]

    contrast_files = geo_scoring.discover_contrast_files(p["geo_cache"])
    gene_set_scores = geo_scoring.build_gene_set_scores(p["geo_cache"], gene_sets_cfg)
    contrast_scores = geo_scoring.contrast_favorable_scores(gene_set_scores)

    io_utils.write_csv(gene_set_scores, p["tables"] / "geo_gene_set_scores.csv")
    io_utils.write_csv(contrast_scores, p["tables"] / "geo_contrast_favorable_scores.csv")

    missing_rows = []
    if gene_set_scores.empty:
        missing_rows.append({
            "evidence": "public_host_response (GSE74988, GSE87368)",
            "status": "missing",
            "note": "No cached GEO limma contrasts found; public host-response recorded as missing, not fabricated.",
        })
    io_utils.write_csv(
        pd.DataFrame(missing_rows, columns=["evidence", "status", "note"]),
        p["audit"] / "03_geo_missing_data.csv",
    )

    n_contrasts = 0 if contrast_scores.empty else len(contrast_scores)
    print(f"[03] gene_set_rows={len(gene_set_scores)} contrasts_scored={n_contrasts} "
          f"contrast_files={len(contrast_files)}")
    if contrast_scores.empty:
        print("[03] WARNING: no GEO contrasts -> public host-response component will be 0 (recorded as missing).")
    return {"gene_set_scores": gene_set_scores, "contrast_scores": contrast_scores}


if __name__ == "__main__":
    run()

