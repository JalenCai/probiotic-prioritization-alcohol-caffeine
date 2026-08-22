"""Assemble the per-strain raw feature matrix feeding the priority model.

Combines:
  * primary_restoration_raw  (primary AI/GEM ranker_score, preserved verbatim)
  * public_host_response_raw (GEO transfer-weighted favorable host response)
  * literature components     (neuroactive + barrier-support, ordinal)
  * feasibility_safety_raw   (bounded deployability/safety, [0,1])
  * penalty_raw              (bounded uncertainty penalty, [0,1])

All component inputs are derived without any wet-lab/qPCR/molecular/glial data.
The builder is fully parameterized so the sensitivity analysis can rebuild it
under alternative transfer rules / evidence-source exclusions.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence

import pandas as pd

from .taxonomy import TaxonMatch, normalize_taxon, is_probiotic_deployable
from . import geo_scoring, literature_scoring

# GEO contrasts whose intervention strain is L. plantarum (LP-specific public evidence)
LP_SPECIFIC_GEO_STRAINS = ("WCFS1", "CIP104448", "CIP104450")


@dataclass
class BuildParams:
    coeff_table: Mapping[str, float]
    exact_only: bool = False                 # no species-level transfer
    exclude_datasets: Sequence[str] = field(default_factory=tuple)
    exclude_geo_strains: Sequence[str] = field(default_factory=tuple)
    exclude_source_ids: Sequence[str] = field(default_factory=tuple)
    exclude_lp_specific: bool = False        # drop LP-specific GEO + literature


def feasibility_safety_raw(match: TaxonMatch, deployable: bool, weights_cfg: Mapping) -> tuple[float, dict]:
    sub = weights_cfg["feasibility_safety_subweights"]
    cap = float(weights_cfg.get("feasibility_safety_cap", 1.0))
    is_lacto_bifido = match.normalized_genus.lower() in {
        "lactobacillus", "lactiplantibacillus", "lacticaseibacillus", "bifidobacterium"
    }
    has_named_strain = bool(match.lp_strain_token) and match.lp_strain_token.lower() not in {"", "sp"}

    criteria = {
        "available_for_animal_testing": 1.0 if deployable else (0.5 if is_lacto_bifido else 0.2),
        "common_probiotic_use": 1.0 if deployable else 0.0,
        "strain_traceability": 1.0 if has_named_strain else 0.5,
        "known_safety_status": 1.0 if deployable else (0.6 if is_lacto_bifido else 0.3),
        "practical_growth_handling": 1.0 if is_lacto_bifido else 0.5,
    }
    score = sum(sub[k] * v for k, v in criteria.items())
    score = min(score, cap)
    return score, criteria


def penalty_raw(
    match: TaxonMatch,
    deployable: bool,
    geo_row: Mapping,
    lit_row: Mapping,
    weights_cfg: Mapping,
) -> tuple[float, dict]:
    sub = weights_cfg["penalty_subweights"]
    cap = float(weights_cfg.get("penalty_cap", 1.0))
    has_named_strain = bool(match.lp_strain_token) and match.lp_strain_token.lower() not in {"", "sp"}
    geo_support = bool(geo_row.get("public_geo_has_support", False))
    exact_support = bool(geo_row.get("public_geo_exact_strain_support", False)) or int(
        lit_row.get("literature_n_exact_strain", 0)
    ) > 0
    total_support = int(geo_row.get("public_geo_n_contrasts", 0)) + int(lit_row.get("literature_n_studies", 0))
    has_any_support = total_support > 0

    flags = {
        "weak_taxonomy_mapping": 1.0 if match.taxonomy_confidence in {"unparsed", "other_taxon"} else 0.0,
        "species_level_transfer_only": 1.0 if (has_any_support and not exact_support) else 0.0,
        "sparse_evidence": 1.0 if total_support < 2 else 0.0,
        "missing_public_data_support": 1.0 if not geo_support else 0.0,
        "uncertain_strain_identity": 1.0 if not has_named_strain else 0.0,
        "ambiguous_lp_alias": 1.0 if match.is_paraplantarum else 0.0,
    }
    penalty = sum(sub[k] * v for k, v in flags.items())
    penalty = min(penalty, cap)
    return penalty, flags


def build_feature_matrix(
    primary: pd.DataFrame,
    manifest: pd.DataFrame,
    gene_set_scores: pd.DataFrame,
    configs: Mapping,
    params: BuildParams,
) -> pd.DataFrame:
    weights_cfg = configs["weights"]
    transfer_rules = configs["transfer"]
    evidence_schema = configs["evidence_schema"]
    geo_strain_map = transfer_rules["geo_intervention_strains"]

    matches = [normalize_taxon(mid, transfer_rules) for mid in primary["model_id"]]

    # --- GEO public host response ---
    contrast_scores = geo_scoring.contrast_favorable_scores(gene_set_scores)
    exclude_geo_strains = tuple(params.exclude_geo_strains)
    if params.exclude_lp_specific:
        exclude_geo_strains = tuple(set(exclude_geo_strains) | set(LP_SPECIFIC_GEO_STRAINS))
    geo_df = geo_scoring.transfer_to_strains(
        contrast_scores, matches, geo_strain_map,
        coeff_table=params.coeff_table,
        exact_only=params.exact_only,
        exclude_datasets=params.exclude_datasets,
        exclude_strains=exclude_geo_strains,
    ).set_index("model_id")

    # --- Literature gut-brain-axis ---
    lit_df = literature_scoring.score_literature_for_strains(
        manifest, matches, weights_cfg,
        coeff_table=params.coeff_table,
        evidence_schema=evidence_schema,
        exact_only=params.exact_only,
        exclude_source_ids=params.exclude_source_ids,
        exclude_lp_specific=params.exclude_lp_specific,
    ).set_index("model_id")

    primary_indexed = primary.set_index("model_id")
    rows = []
    for m in matches:
        mid = m.raw_model_id
        deployable = is_probiotic_deployable(m, transfer_rules)
        geo_row = geo_df.loc[mid].to_dict() if mid in geo_df.index else {}
        lit_row = lit_df.loc[mid].to_dict() if mid in lit_df.index else {}
        feas, feas_detail = feasibility_safety_raw(m, deployable, weights_cfg)
        pen, pen_detail = penalty_raw(m, deployable, geo_row, lit_row, weights_cfg)

        primary_score = float(primary_indexed.loc[mid, "ranker_score"])
        neuro = float(lit_row.get("literature_neuroactive_raw", 0.0))
        barrier = float(lit_row.get("literature_barrier_support_raw", 0.0))

        row = {
            "model_id": mid,
            "normalized_taxon": m.normalized_taxon,
            "normalized_genus": m.normalized_genus,
            "normalized_species": m.normalized_species,
            "normalized_strain": m.normalized_strain,
            "is_lp_exact": m.is_lp_exact,
            "is_paraplantarum": m.is_paraplantarum,
            "taxonomy_confidence": m.taxonomy_confidence,
            "is_probiotic_deployable": deployable,
            # raw component inputs
            "primary_restoration_raw": primary_score,
            "public_host_response_raw": float(geo_row.get("public_host_response_raw", 0.0)),
            "gut_brain_axis_raw": neuro + barrier,
            "literature_neuroactive_raw": neuro,
            "literature_barrier_support_raw": barrier,
            "feasibility_safety_raw": feas,
            "penalty_raw": pen,
            # evidence/transfer reporting
            "evidence_level": geo_row.get("public_geo_evidence_level", "no_transferable_evidence"),
            "transfer_coefficient": float(geo_row.get("public_geo_best_transfer_coeff", 0.0)),
            "public_geo_has_support": bool(geo_row.get("public_geo_has_support", False)),
            "public_geo_exact_strain_support": bool(geo_row.get("public_geo_exact_strain_support", False)),
            "public_geo_n_contrasts": int(geo_row.get("public_geo_n_contrasts", 0)),
            "public_geo_contributing": geo_row.get("public_geo_contributing", ""),
            "literature_n_studies": int(lit_row.get("literature_n_studies", 0)),
            "literature_n_exact_strain": int(lit_row.get("literature_n_exact_strain", 0)),
            "feasibility_detail": ";".join(f"{k}={v:g}" for k, v in feas_detail.items()),
            "penalty_detail": ";".join(f"{k}={v:g}" for k, v in pen_detail.items()),
            "wetlab_outcomes_used": False,
        }
        rows.append(row)
    return pd.DataFrame(rows)

