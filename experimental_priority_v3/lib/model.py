"""Deterministic secondary experimental-priority scoring + ranking.

Components are normalized (z / minmax) across all ranked strains, weighted by
fixed config weights, summed, and the bounded penalty is subtracted. Baseline
primary scores/ranks are read but NEVER overwritten.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

COMPONENTS = [
    "primary_restoration_component",
    "public_host_response_component",
    "gut_brain_axis_plausibility_component",
    "feasibility_safety_component",
]

RAW_FOR_COMPONENT = {
    "primary_restoration_component": "primary_restoration_raw",
    "public_host_response_component": "public_host_response_raw",
    "gut_brain_axis_plausibility_component": "gut_brain_axis_raw",
    "feasibility_safety_component": "feasibility_safety_raw",
}


def _zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    if sd == 0 or np.isnan(sd):
        return pd.Series(0.0, index=s.index)
    return (s - s.mean()) / sd


def _minmax(s: pd.Series) -> pd.Series:
    lo, hi = s.min(), s.max()
    if hi - lo == 0 or np.isnan(hi - lo):
        return pd.Series(0.0, index=s.index)
    return (s - lo) / (hi - lo)


def _normalize(s: pd.Series, method: str) -> pd.Series:
    if method == "z":
        return _zscore(s)
    if method == "minmax":
        return _minmax(s)
    return s  # raw


@dataclass
class Scenario:
    name: str
    enabled_components: Sequence[str] = field(default_factory=lambda: list(COMPONENTS))
    use_penalty: bool = True
    description: str = ""


def score(features: pd.DataFrame, weights_cfg: Mapping, scenario: Scenario | None = None) -> pd.DataFrame:
    """Compute experimental-priority score + ranks for a feature matrix."""
    if scenario is None:
        scenario = Scenario("full", description="Full model")
    cw = weights_cfg["component_weights"]
    norm = weights_cfg["normalization"]
    pen_coeff = float(weights_cfg["penalty_coefficient"])

    df = features.copy()
    # Normalize each component from its raw input
    for comp in COMPONENTS:
        raw_col = RAW_FOR_COMPONENT[comp]
        df[comp] = _normalize(df[raw_col].astype(float), norm.get(comp, "z"))
        if comp not in scenario.enabled_components:
            df[comp] = 0.0
    # Penalty component (already bounded 0..1)
    df["penalty_uncertainty_component"] = df["penalty_raw"].astype(float)

    weighted = np.zeros(len(df))
    for comp in COMPONENTS:
        weighted = weighted + float(cw[comp]) * df[comp].to_numpy()
    if scenario.use_penalty:
        weighted = weighted - pen_coeff * df["penalty_uncertainty_component"].to_numpy()

    df["experimental_priority_score"] = weighted

    # Deterministic ranking: sort by score desc, tie-break by model_id for stability
    df = df.sort_values(
        ["experimental_priority_score", "model_id"], ascending=[False, True]
    ).reset_index(drop=True)
    df["experimental_priority_rank_overall"] = np.arange(1, len(df) + 1)

    prob = df[df["is_probiotic_deployable"]].copy()
    prob = prob.sort_values(
        ["experimental_priority_score", "model_id"], ascending=[False, True]
    )
    prob_rank = {mid: i + 1 for i, mid in enumerate(prob["model_id"])}
    df["experimental_priority_rank_among_probiotics"] = (
        df["model_id"].map(prob_rank).astype("Int64")
    )
    return df


def attach_baseline(df: pd.DataFrame, primary: pd.DataFrame, translational: pd.DataFrame) -> pd.DataFrame:
    """Attach preserved baseline primary scores/ranks (never recomputed)."""
    out = df.copy()
    pr = primary.set_index("model_id")["ranker_score"]
    out["primary_ranker_score"] = out["model_id"].map(pr)
    tr = translational.set_index("model_id")
    out["primary_rank_overall"] = out["model_id"].map(tr["rank_overall"]).astype("Int64")
    out["primary_rank_among_probiotics"] = (
        out["model_id"].map(tr["rank_among_probiotics"]).astype("Float64")
    )
    return out

