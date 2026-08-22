"""Path resolution, config loading, hashing, and deterministic IO helpers."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import yaml


def project_root() -> Path:
    """publication_analysis/ directory (parent of lib/)."""
    return Path(__file__).resolve().parents[1]


def paths() -> dict[str, Path]:
    root = project_root()
    return {
        "root": root,
        "config": root / "config",
        "data": root / "data",
        "geo_cache": root / "data" / "geo_cache",
        "literature": root / "data" / "literature",
        "primary": root / "data" / "primary",
        "strain_features": root / "data" / "strain_features",
        "data_manifest": root / "data_manifest",
        "tables": root / "outputs" / "tables",
        "figures": root / "outputs" / "figures",
        "reports": root / "outputs" / "reports",
        "audit": root / "outputs" / "audit",
        "tests": root / "tests",
    }


def ensure_output_dirs() -> None:
    p = paths()
    for key in ("tables", "figures", "reports", "audit"):
        p[key].mkdir(parents=True, exist_ok=True)


def load_yaml(path: Path) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def load_configs() -> dict:
    p = paths()
    return {
        "weights": load_yaml(p["config"] / "experimental_priority_weights.yaml"),
        "transfer": load_yaml(p["config"] / "strain_transfer_rules.yaml"),
        "gene_sets": load_yaml(p["config"] / "gene_sets.yaml"),
        "evidence_schema": load_yaml(p["config"] / "evidence_schema.yaml"),
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path)


def write_csv(df: pd.DataFrame, path: Path) -> Path:
    """Deterministic CSV write: stable column order, no index, LF newlines."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n")
    return path


def write_json(obj: dict, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True, default=str)
        fh.write("\n")
    return path


def git_commit_hash() -> str | None:
    """Best-effort git commit hash; None if not a repo / git unavailable."""
    import subprocess

    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(project_root()),
            capture_output=True,
            text=True,
            timeout=10,
        )
        if out.returncode == 0:
            return out.stdout.strip()
    except Exception:
        pass
    return None


# Fixed run timestamp policy: deterministic pipelines must not embed wall-clock
# time inside ranking outputs. The audit report records a timestamp, but it is
# sourced from an explicit env var when reproducibility checks are run.
def run_timestamp() -> str:
    import os
    from datetime import datetime, timezone

    override = os.environ.get("PUBLICATION_RUN_TIMESTAMP")
    if override:
        return override
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

