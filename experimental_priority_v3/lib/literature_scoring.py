"""Curated-literature ordinal evidence -> per-strain gut-brain-axis components.

Literature statements are ORDINAL/CATEGORICAL. effect_value is an ordinal code
(from effect_strength), never a raw quantitative experimental measurement.
Each row's contribution = effect_value * study_quality * context_relevance *
transfer_coefficient. Pending/raw-required rows do not contribute.
"""
from __future__ import annotations

from typing import Mapping, Sequence

import pandas as pd

from .taxonomy import (
    TaxonMatch,
    transfer_match_type,
    transfer_coefficient,
)


def usable_manifest(manifest: pd.DataFrame, evidence_schema: Mapping) -> pd.DataFrame:
    allowed_scales = set(evidence_schema.get("allowed_effect_scales", []))
    df = manifest.copy()
    df["effect_value_num"] = pd.to_numeric(df.get("effect_value"), errors="coerce")
    usable = df[
        df["effect_value_num"].notna()
        & df["effect_scale"].astype(str).isin(allowed_scales)
        & (df["source_type"].astype(str) == "curated_literature")
    ].copy()
    return usable


def score_literature_for_strains(
    manifest: pd.DataFrame,
    candidate_matches: Sequence[TaxonMatch],
    weights_cfg: Mapping,
    coeff_table: Mapping[str, float],
    evidence_schema: Mapping,
    exact_only: bool = False,
    exclude_source_ids: Sequence[str] = (),
    exclude_lp_specific: bool = False,
) -> pd.DataFrame:
    """Return per-strain literature component scores split into neuroactive and
    barrier-support feature groups (both feed gut-brain-axis plausibility).
    """
    usable = usable_manifest(manifest, evidence_schema)
    usable = usable[~usable["source_id"].astype(str).isin(set(exclude_source_ids))]

    sq_table = weights_cfg["study_quality"]
    cr_table = weights_cfg["context_relevance"]
    groups = weights_cfg["gut_brain_axis_feature_groups"]
    neuro_features = set(groups["neuroactive"])
    barrier_features = set(groups["barrier_support"])

    rows = []
    for m in candidate_matches:
        neuro = 0.0
        barrier = 0.0
        n_exact = 0
        n_species = 0
        n_studies = 0
        best_coeff = 0.0
        for _, ev in usable.iterrows():
            # LP-specific evidence removal: drop plantarum-targeted rows
            ev_species = str(ev.get("normalized_species", "")).lower()
            if exclude_lp_specific and ev_species == "plantarum":
                continue
            mt = transfer_match_type(
                m, "Lactobacillus", ev_species, str(ev.get("normalized_strain", ""))
            )
            if exact_only and mt not in ("exact_strain", "close_strain"):
                continue
            coeff = transfer_coefficient(mt, coeff_table)
            if coeff <= 0:
                continue
            sq = float(sq_table.get(str(ev.get("study_quality", "")), 0.0))
            cr = float(cr_table.get(str(ev.get("context_relevance", "")), 0.0))
            contribution = float(ev["effect_value_num"]) * sq * cr * coeff
            feature = str(ev.get("feature_name", ""))
            if feature in neuro_features:
                neuro += contribution
            elif feature in barrier_features:
                barrier += contribution
            else:
                neuro += contribution  # default any other curated feature to neuroactive group
            n_studies += 1
            n_exact += int(mt == "exact_strain")
            n_species += int(mt.startswith("same_species"))
            best_coeff = max(best_coeff, coeff)
        rows.append({
            "model_id": m.raw_model_id,
            "literature_neuroactive_raw": neuro,
            "literature_barrier_support_raw": barrier,
            "literature_total_raw": neuro + barrier,
            "literature_n_studies": n_studies,
            "literature_n_exact_strain": n_exact,
            "literature_n_species_transfer": n_species,
            "literature_best_coeff": best_coeff,
            "literature_has_support": n_studies > 0,
        })
    return pd.DataFrame(rows)

