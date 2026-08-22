"""07 - Publication-ready figures from the secondary-model outputs."""
from __future__ import annotations

import _bootstrap  # noqa: F401

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lib import io_utils

plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "savefig.bbox": "tight"})


def _short(mid: str) -> str:
    return mid.replace("M_", "").replace("_", " ")


def fig_top20(tables, figures, src, fname, title, rank_col):
    df = pd.read_csv(tables / src).sort_values(rank_col).head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8, 7))
    colors = ["#c0392b" if ("plantarum" in t and "para" not in t) else "#34618f"
              for t in df["normalized_taxon"].astype(str)]
    ax.barh([_short(m) for m in df["model_id"]], df["experimental_priority_score"], color=colors)
    ax.set_xlabel("Experimental-priority score")
    ax.set_title(title)
    ax.margins(y=0.01)
    handles = [plt.Rectangle((0, 0), 1, 1, color="#c0392b"),
               plt.Rectangle((0, 0), 1, 1, color="#34618f")]
    ax.legend(handles, ["L. plantarum (LP)", "other"], loc="lower right", fontsize=8)
    fig.savefig(figures / fname)
    plt.close(fig)


def fig_lp_waterfall(tables, figures):
    contrib = pd.read_csv(tables / "experimental_priority_component_contributions.csv")
    pub = pd.read_csv(tables / "lp_rank_summary_publication.csv")
    # best-ranked exact LP row
    lp_ids = pub.sort_values("experimental_priority_rank_overall")["model_id"].tolist()
    row = None
    for mid in lp_ids:
        sub = contrib[contrib["model_id"] == mid]
        if len(sub):
            row = sub.iloc[0]
            break
    if row is None:
        return
    comp_cols = [c for c in contrib.columns if c.startswith("contrib_")]
    vals = [float(row[c]) for c in comp_cols]
    labels = [c.replace("contrib_", "").replace("_component", "").replace("_", " ") for c in comp_cols]

    fig, ax = plt.subplots(figsize=(8, 5))
    cum = 0.0
    for i, (lab, v) in enumerate(zip(labels, vals)):
        ax.bar(i, v, bottom=cum if v >= 0 else cum + v, color="#2e7d32" if v >= 0 else "#c0392b")
        cum += v
    ax.axhline(0, color="k", lw=0.6)
    ax.bar(len(vals), cum, color="#1f3b57")
    ax.set_xticks(range(len(vals) + 1))
    ax.set_xticklabels(labels + ["FINAL SCORE"], rotation=35, ha="right")
    ax.set_ylabel("Weighted contribution")
    ax.set_title(f"LP experimental-priority component waterfall\n({_short(str(row['model_id']))})")
    fig.savefig(figures / "lp_rank_component_waterfall.png")
    plt.close(fig)


def fig_sensitivity(tables, figures):
    s = pd.read_csv(tables / "experimental_priority_sensitivity.csv")
    s = s.dropna(subset=["lp_rank_among_probiotics"])
    fig, ax = plt.subplots(figsize=(9, 6))
    y = np.arange(len(s))
    ax.barh(y, s["lp_rank_among_probiotics"], color="#34618f")
    ax.set_yticks(y)
    ax.set_yticklabels(s["scenario"], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("LP rank among probiotic-deployable strains (lower = higher priority)")
    ax.set_title("LP experimental-priority rank across sensitivity scenarios")
    for yi, v in zip(y, s["lp_rank_among_probiotics"]):
        ax.text(v + 0.3, yi, str(int(v)), va="center", fontsize=8)
    fig.savefig(figures / "sensitivity_lp_rank_plot.png")
    plt.close(fig)


def fig_heatmap(tables, figures):
    contrib = pd.read_csv(tables / "experimental_priority_component_contributions.csv")
    contrib = contrib.sort_values("experimental_priority_rank_overall").head(20)
    comp_cols = [c for c in contrib.columns if c.startswith("contrib_")]
    mat = contrib[comp_cols].to_numpy()
    fig, ax = plt.subplots(figsize=(9, 8))
    vmax = np.nanmax(np.abs(mat)) or 1.0
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(comp_cols)))
    ax.set_xticklabels([c.replace("contrib_", "").replace("_component", "").replace("_", " ") for c in comp_cols],
                       rotation=35, ha="right")
    ax.set_yticks(range(len(contrib)))
    ax.set_yticklabels([_short(m) for m in contrib["model_id"]], fontsize=7)
    fig.colorbar(im, ax=ax, label="Weighted contribution")
    ax.set_title("Component contributions, top 20 experimental-priority strains")
    fig.savefig(figures / "component_contribution_heatmap.png")
    plt.close(fig)


def run():
    p = io_utils.paths()
    fig_top20(p["tables"], p["figures"], "top30_experimental_priority_overall.csv",
              "top20_experimental_priority_overall.png",
              "Top 20 experimental-priority strains (overall)", "experimental_priority_rank_overall")
    fig_top20(p["tables"], p["figures"], "top30_experimental_priority_probiotic.csv",
              "top20_experimental_priority_probiotic.png",
              "Top 20 experimental-priority strains (probiotic-deployable)",
              "experimental_priority_rank_among_probiotics")
    fig_lp_waterfall(p["tables"], p["figures"])
    fig_sensitivity(p["tables"], p["figures"])
    fig_heatmap(p["tables"], p["figures"])
    print("[07] figures written to outputs/figures/")


if __name__ == "__main__":
    run()

