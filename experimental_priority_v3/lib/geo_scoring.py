"""Public host-response scoring from GEO RMA/limma contrasts.

Inputs are limma topTable CSVs (one per probiotic-vs-comparator contrast),
already produced by RMA + limma (script 02). This module:
  1. Scores curated host-response gene sets within each contrast (signed,
     oriented by favorable_direction).
  2. Transfers each contrast's favorable host-response score onto candidate
     model strains using explicit transfer coefficients.

No wet-lab, qPCR, molecular, or figure-derived values are read here — only
public transcriptomic logFC / moderated-t statistics.
"""
from __future__ import annotations

from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from .taxonomy import (
    TaxonMatch,
    transfer_match_type,
    transfer_coefficient,
    evidence_level_from_match_type,
)

# Contrasts where the probiotic arm is the SECOND term (comparator-vs-probiotic)
# are oriented so the statistic always describes "probiotic relative to
# comparator". All cached contrasts are named strain_vs_comparator, so the
# limma statistic sign already means "up in probiotic". No flipping needed.


def discover_contrast_files(geo_cache: Path) -> list[Path]:
    return sorted(geo_cache.glob("GSE*_limma_*_vs_*.csv"))


def _gene_stat_lookup(df: pd.DataFrame) -> dict[str, float]:
    """Map UPPER(gene_symbol) -> moderated t-statistic (collapse dup symbols by max |t|)."""
    sub = df[["gene_symbol", "t"]].dropna()
    sub = sub.assign(sym=sub["gene_symbol"].astype(str).str.upper())
    sub = sub.assign(abst=sub["t"].abs())
    sub = sub.sort_values("abst", ascending=False).drop_duplicates("sym")
    return dict(zip(sub["sym"], sub["t"]))


def score_gene_sets_for_contrast(
    contrast_df: pd.DataFrame,
    gene_sets_cfg: Mapping,
    dataset: str,
    contrast_name: str,
    strain: str,
    comparator: str,
    source_file: str,
) -> pd.DataFrame:
    lookup = _gene_stat_lookup(contrast_df)
    min_cov = float(gene_sets_cfg.get("min_coverage_fraction", 0.5))
    rows = []
    for set_name, spec in gene_sets_cfg["gene_sets"].items():
        genes = [g.upper() for g in spec["genes"]]
        present = [g for g in genes if g in lookup]
        coverage = len(present) / len(genes) if genes else 0.0
        mean_signed = float(np.mean([lookup[g] for g in present])) if present else 0.0
        direction = spec.get("favorable_direction", "neutral")
        if direction == "up":
            oriented = mean_signed
        elif direction == "down":
            oriented = -mean_signed
        else:
            oriented = 0.0  # neutral sets are magnitude-only, not signed
        include = bool(spec.get("include_in_host_response", False)) and direction in ("up", "down")
        usable = include and coverage >= min_cov
        rows.append({
            "dataset": dataset,
            "contrast": contrast_name,
            "strain": strain,
            "comparator": comparator,
            "gene_set": set_name,
            "favorable_direction": direction,
            "n_genes_requested": len(genes),
            "n_genes_present": len(present),
            "coverage_fraction": round(coverage, 4),
            "mean_signed_statistic": round(mean_signed, 6),
            "oriented_favorable_score": round(oriented, 6),
            "included_in_host_response": include,
            "used_for_contrast_score": usable,
            "absolute_modulation": round(abs(mean_signed), 6),
            "genes_present": ";".join(sorted(present)),
            "genes_missing": ";".join(sorted(set(genes) - set(present))),
            "source_file": source_file,
        })
    return pd.DataFrame(rows)


def build_gene_set_scores(geo_cache: Path, gene_sets_cfg: Mapping) -> pd.DataFrame:
    """Score gene sets for all available contrasts. Empty frame if none found."""
    frames = []
    for path in discover_contrast_files(geo_cache):
        df = pd.read_csv(path)
        if df.empty or "gene_symbol" not in df.columns or "t" not in df.columns:
            continue
        dataset = str(df["dataset"].iloc[0]) if "dataset" in df.columns else path.stem.split("_")[0]
        contrast_name = str(df["contrast"].iloc[0]) if "contrast" in df.columns else path.stem
        strain = str(df["strain"].iloc[0]) if "strain" in df.columns else ""
        comparator = str(df["comparator"].iloc[0]) if "comparator" in df.columns else ""
        frames.append(
            score_gene_sets_for_contrast(
                df, gene_sets_cfg, dataset, contrast_name, strain, comparator, path.name
            )
        )
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def contrast_favorable_scores(gene_set_scores: pd.DataFrame) -> pd.DataFrame:
    """Collapse gene-set scores to one favorable host-response score per contrast."""
    if gene_set_scores.empty:
        return pd.DataFrame(
            columns=["dataset", "contrast", "strain", "comparator",
                     "contrast_favorable_score", "n_gene_sets_used"]
        )
    used = gene_set_scores[gene_set_scores["used_for_contrast_score"]]
    grp = (
        used.groupby(["dataset", "contrast", "strain", "comparator"], as_index=False)
        .agg(contrast_favorable_score=("oriented_favorable_score", "mean"),
             n_gene_sets_used=("oriented_favorable_score", "size"))
    )
    return grp


def transfer_to_strains(
    contrast_scores: pd.DataFrame,
    candidate_matches: Sequence[TaxonMatch],
    geo_strain_map: Mapping,
    coeff_table: Mapping[str, float],
    exact_only: bool = False,
    exclude_datasets: Sequence[str] = (),
    exclude_strains: Sequence[str] = (),
) -> pd.DataFrame:
    """Transfer contrast-level favorable scores onto candidate strains.

    Returns one row per candidate with the transfer-weighted public host-response
    raw value and the best (highest-coefficient) evidence level achieved.
    """
    exclude_datasets = set(exclude_datasets)
    exclude_strains = set(exclude_strains)
    scored = contrast_scores[~contrast_scores["dataset"].isin(exclude_datasets)].copy()
    scored = scored[~scored["strain"].isin(exclude_strains)]

    out_rows = []
    for m in candidate_matches:
        num = 0.0
        denom = 0.0
        best_coeff = 0.0
        best_match_type = "no_transferable_evidence"
        n_contrasts = 0
        contributing = []
        for _, c in scored.iterrows():
            info = geo_strain_map.get(c["strain"], {})
            mt = transfer_match_type(
                m, info.get("genus", ""), info.get("species", ""), info.get("strain", "")
            )
            if exact_only and mt not in ("exact_strain", "close_strain"):
                continue
            coeff = transfer_coefficient(mt, coeff_table)
            if coeff <= 0:
                continue
            num += coeff * float(c["contrast_favorable_score"])
            denom += coeff
            n_contrasts += 1
            contributing.append(f"{c['dataset']}:{c['contrast']}({mt}={coeff:g})")
            if coeff > best_coeff:
                best_coeff, best_match_type = coeff, mt
        host_raw = (num / denom) if denom > 0 else 0.0
        out_rows.append({
            "model_id": m.raw_model_id,
            "public_host_response_raw": host_raw,
            "public_geo_best_transfer_coeff": best_coeff,
            "public_geo_best_match_type": best_match_type,
            "public_geo_evidence_level": evidence_level_from_match_type(best_match_type),
            "public_geo_n_contrasts": n_contrasts,
            "public_geo_has_support": denom > 0,
            "public_geo_exact_strain_support": best_match_type in ("exact_strain", "close_strain"),
            "public_geo_contributing": ";".join(contributing),
        })
    return pd.DataFrame(out_rows)

