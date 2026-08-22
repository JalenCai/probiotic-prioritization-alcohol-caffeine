"""04 - Build the per-strain raw feature matrix for the secondary model.

Assembles all five component inputs (primary restoration, public host response,
gut-brain-axis literature, feasibility/safety, penalty) under the FULL-model
transfer rules. Writes the feature matrix used by scoring (05) and as the
baseline for sensitivity rebuilds (06).
"""
from __future__ import annotations

import _bootstrap  # noqa: F401

from lib import io_utils, features
from lib.features import BuildParams

import importlib.util
from pathlib import Path


def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build() -> dict:
    p = io_utils.paths()
    cfg = io_utils.load_configs()

    s01 = _load_module(p["root"] / "scripts" / "01_load_primary_ranker_outputs.py", "s01")
    s03 = _load_module(p["root"] / "scripts" / "03_geo_gene_set_scoring.py", "s03")
    loaded = s01.load()
    geo = s03.run()

    manifest = io_utils.read_csv(p["literature"] / "strain_evidence_manifest.csv")

    params = BuildParams(coeff_table=cfg["transfer"]["transfer_coefficients"])
    feat = features.build_feature_matrix(
        primary=loaded["primary"],
        manifest=manifest,
        gene_set_scores=geo["gene_set_scores"],
        configs=cfg,
        params=params,
    )
    io_utils.write_csv(feat, p["tables"] / "experimental_priority_feature_matrix.csv")
    print(f"[04] feature matrix rows={len(feat)} "
          f"strains_with_geo_support={int(feat['public_geo_has_support'].sum())} "
          f"strains_with_literature={int((feat['literature_n_studies']>0).sum())}")
    return {"features": feat, "loaded": loaded}


if __name__ == "__main__":
    build()

