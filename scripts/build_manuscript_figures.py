#!/usr/bin/env python3
"""Build compact, manuscript-sized Figures 1, 3, 4, and 5.

All newly drawn text is >=8 pt. Figure 1D/E retain raster text from the only
available pathway exports; they are cropped and issued as full-width panels so
their effective text size is not reduced by a multi-panel page layout.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from PIL import Image, ImageChops
from scipy.cluster.hierarchy import leaves_list, linkage

MIN_FONT_PT = 8
FULL_WIDTH_IN = 7.2

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": MIN_FONT_PT,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def trim_white(image: Image.Image, threshold: int = 12, padding: int = 24) -> Image.Image:
    rgb = image.convert("RGB")
    diff = ImageChops.difference(rgb, Image.new("RGB", rgb.size, "white")).convert("L")
    mask = diff.point(lambda x: 255 if x > threshold else 0)
    bbox = mask.getbbox()
    if not bbox:
        return rgb
    left, top, right, bottom = bbox
    return rgb.crop((max(0, left-padding), max(0, top-padding),
                     min(rgb.width, right+padding), min(rgb.height, bottom+padding)))


def save_all(fig: plt.Figure, stem: Path, *, svg: bool = True) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    pdf = stem.with_suffix(".pdf")
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.03)
    if svg:
        svg_path = stem.with_suffix(".svg")
        fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.03)
    png = stem.with_suffix(".png")
    fig.savefig(png, dpi=600, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    # Some Matplotlib/FreeType combinations can silently emit an empty PDF.
    # Perform the fallback only after the figure and all backends are closed so
    # no deferred finalizer can truncate the repaired file.
    if svg and (not pdf.exists() or pdf.stat().st_size == 0):
        subprocess.run(
            ["inkscape", str(svg_path), "--export-type=pdf",
             f"--export-filename={pdf}"],
            check=True,
        )
    if svg:
        # Use the verified SVG as the canonical rasterization source. This
        # avoids intermittent truncated PNGs from the container's Agg backend.
        subprocess.run(
            ["inkscape", str(svg_path), "--export-type=png",
             "--export-dpi=600", f"--export-filename={png}"],
            check=True,
        )
        with Image.open(png) as check:
            check.verify()
    # Pillow's direct TIFF writer is more portable than the Matplotlib TIFF path.
    with Image.open(png) as rendered:
        tiff = stem.with_suffix(".tiff")
        rgb = rendered.convert("RGB")
        rgb.save(tiff, compression="tiff_lzw", dpi=(600, 600))
        try:
            with Image.open(tiff) as check:
                check.verify()
        except Exception:
            # Pillow's LZW writer can fail for a small subset of large images;
            # Deflate is a lossless publication-safe fallback.
            rgb.save(tiff, compression="tiff_adobe_deflate", dpi=(600, 600))


def raster_panel(source: Path, stem: Path, panel: str, title: str,
                 crop: tuple[int, int, int, int] | None = None,
                 whiteout: list[tuple[int, int, int, int]] | None = None) -> dict:
    image = Image.open(source)
    if crop is not None:
        image = image.crop(crop)
    if whiteout:
        image = image.convert("RGB")
        for box in whiteout:
            image.paste("white", box)
    image = trim_white(image)
    # Retain the native image aspect at full 7.2-inch manuscript width.
    height = FULL_WIDTH_IN * image.height / image.width
    fig, ax = plt.subplots(figsize=(FULL_WIDTH_IN, height + 0.38))
    ax.imshow(image)
    ax.axis("off")
    fig.text(0.015, 0.988, panel, ha="left", va="top", fontsize=12, fontweight="bold")
    fig.text(0.055, 0.988, title, ha="left", va="top", fontsize=10, fontweight="bold")
    fig.subplots_adjust(left=0.01, right=0.995, bottom=0.005, top=0.955)
    save_all(fig, stem, svg=False)
    return {"panel": panel, "source": source.name, "cropped_width_px": image.width,
            "cropped_height_px": image.height, "manuscript_width_in": FULL_WIDTH_IN}


def venn(ax, left_only: int, right_only: int, overlap: int, letter: str, direction: str) -> None:
    ax.add_patch(Circle((0.43, 0.48), 0.30, color="#5B8FF9", alpha=0.55, lw=1.2))
    ax.add_patch(Circle((0.61, 0.48), 0.30, color="#F6BD16", alpha=0.55, lw=1.2))
    ax.text(0.28, 0.48, str(left_only), ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(0.52, 0.48, str(overlap), ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(0.76, 0.48, str(right_only), ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(0.30, 0.11, "Alcohol", ha="center", fontsize=9)
    ax.text(0.74, 0.11, "Caffeine", ha="center", fontsize=9)
    ax.text(0.02, 0.98, letter, transform=ax.transAxes, va="top", fontsize=12, fontweight="bold")
    ax.set_title(f"{direction} metabolites", pad=3, fontsize=10, fontweight="bold")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.axis("off")


def build_figure3(workbook: Path, outdir: Path, datadir: Path) -> None:
    raw = pd.read_excel(workbook, sheet_name="Venn")
    raw = raw.iloc[:9, :17].copy()
    raw = raw.set_index(raw.columns[0])
    raw.index.name = "Metabolite"
    raw = raw.apply(pd.to_numeric, errors="coerce")
    datadir.mkdir(parents=True, exist_ok=True)
    raw.to_csv(datadir / "figure3c_abundance_matrix.csv")

    positive = raw.to_numpy()[raw.to_numpy() > 0]
    pseudocount = float(positive.min() / 2)
    logged = np.log10(raw.to_numpy() + pseudocount)
    mean = logged.mean(axis=1, keepdims=True)
    sd = logged.std(axis=1, ddof=1, keepdims=True)
    z = (logged - mean) / np.where(sd == 0, 1, sd)
    order = leaves_list(linkage(z, method="average", metric="euclidean"))
    clustered = pd.DataFrame(z[order], index=raw.index[order], columns=raw.columns)
    clustered.to_csv(datadir / "figure3c_row_zscores_clustered.csv")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 6.35))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.75], hspace=0.18, wspace=0.12)
    venn(fig.add_subplot(gs[0, 0]), 271, 310, 2, "A", "Downregulated")
    venn(fig.add_subplot(gs[0, 1]), 1639, 86, 7, "B", "Upregulated")

    ax = fig.add_subplot(gs[1, :])
    im = ax.imshow(clustered, cmap="RdBu_r", aspect="auto", vmin=-2.5, vmax=2.5,
                   interpolation="nearest")
    ax.set_xticks(np.arange(clustered.shape[1]))
    ax.set_xticklabels(clustered.columns, rotation=45, ha="right", rotation_mode="anchor", fontsize=8)
    ax.set_yticks(np.arange(clustered.shape[0]))
    ax.set_yticklabels(clustered.index, fontsize=8)
    ax.set_xlabel("Sample", fontsize=9)
    ax.set_ylabel("")
    ax.tick_params(length=0)
    ax.axvline(7.5, color="black", lw=1.1)
    ax.text(0.25, 1.015, "Control", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=9, fontweight="bold")
    ax.text(0.75, 1.015, "Exposure", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=9, fontweight="bold")
    ax.text(-0.31, 1.08, "C", transform=ax.transAxes, va="top", fontsize=12, fontweight="bold")
    ax.set_title("Shared alcohol–caffeine metabolites", fontsize=10, fontweight="bold", pad=31)
    cbar = fig.colorbar(im, ax=ax, fraction=0.026, pad=0.016)
    cbar.ax.tick_params(labelsize=8)
    cbar.set_label("Row z-score of log$_{10}$ abundance", fontsize=8)
    fig.subplots_adjust(left=0.34, right=0.965, top=0.97, bottom=0.11)
    save_all(fig, outdir / "Figure3_compact")


def clean_model_label(model_id: str) -> str:
    """Convert AGORA-style model identifiers into readable plot labels."""
    label = str(model_id)
    if label.startswith("M_"):
        label = label[2:]
    return label.replace("_", " ")


def build_figure4(root: Path, outdir: Path, datadir: Path) -> None:
    """Rebuild the primary-model top-five panels from frozen ranking tables."""
    scores = pd.read_csv(root / "primary_model/outputs/primary_ranker_scores.csv")
    translational = pd.read_csv(
        root / "primary_model/outputs/translational_priority_ranking.csv"
    )

    overall = scores.sort_values("ranker_score", ascending=False).head(5).copy()
    probiotic = (
        translational.dropna(subset=["rank_among_probiotics"])
        .sort_values("ranker_score", ascending=False)
        .head(5)[["model_id", "ranker_score"]]
        .copy()
    )
    overall.insert(0, "category", "overall")
    probiotic.insert(0, "category", "probiotic_deployable")
    pd.concat([overall, probiotic], ignore_index=True).to_csv(
        datadir / "figure4_top5_inputs.csv", index=False
    )

    fig, axes = plt.subplots(2, 1, figsize=(FULL_WIDTH_IN, 6.4))
    for ax, data, panel, title, color in [
        (axes[0], overall, "A", "Top five overall candidates", "#4C78A8"),
        (axes[1], probiotic, "B", "Top five probiotic-deployable candidates", "#59A14F"),
    ]:
        plot_data = data.iloc[::-1]
        ax.barh(
            [clean_model_label(x) for x in plot_data["model_id"]],
            plot_data["ranker_score"],
            color=color,
            edgecolor="white",
        )
        ax.set_xlabel("Primary ranker score")
        ax.set_title(title, fontsize=10, fontweight="bold", pad=6)
        ax.text(0.01, 0.99, panel, transform=ax.transAxes,
                fontsize=12, fontweight="bold", va="top", ha="left")
        ax.grid(axis="x", color="#D9D9D9", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", labelsize=8)
    fig.subplots_adjust(left=0.48, right=0.98, bottom=0.08, top=0.96, hspace=0.46)
    save_all(fig, outdir / "Figure4")


def build_figure5(root: Path, outdir: Path, datadir: Path) -> None:
    """Rebuild secondary-model diagnostics from the frozen v3 outputs."""
    table_dir = root / "experimental_priority_v3/outputs/tables"
    ranking = pd.read_csv(table_dir / "experimental_priority_ranking_publication.csv")
    sensitivity = pd.read_csv(table_dir / "experimental_priority_sensitivity.csv")

    lp = ranking[
        (ranking["normalized_taxon"] == "Lactobacillus_plantarum")
        & (ranking["is_probiotic_deployable"].astype(str).str.lower() == "true")
    ].sort_values("experimental_priority_rank_among_probiotics").iloc[0]

    components = pd.DataFrame({
        "component": [
            "Primary restoration",
            "Public host response",
            "Gut-brain plausibility",
            "Feasibility/safety",
            "Uncertainty penalty",
        ],
        "contribution": [
            lp["primary_restoration_component"] * 0.40,
            lp["public_host_response_component"] * 0.25,
            lp["gut_brain_axis_plausibility_component"] * 0.20,
            lp["feasibility_safety_component"] * 0.15,
            -lp["penalty_uncertainty_component"] * 0.15,
        ],
    })

    scenario_order = [
        "full_model",
        "primary_restoration_only",
        "public_geo_only",
        "no_curated_literature",
        "no_feasibility_safety",
        "no_species_level_transfer",
        "no_lp_specific_evidence",
    ]
    scenario_labels = {
        "full_model": "Full fixed model",
        "primary_restoration_only": "Primary restoration only",
        "public_geo_only": "Primary + public GEO only",
        "no_curated_literature": "No curated literature",
        "no_feasibility_safety": "No feasibility/safety",
        "no_species_level_transfer": "Exact/close transfer only",
        "no_lp_specific_evidence": "No LP-specific evidence",
    }
    selected = (
        sensitivity.set_index("scenario").loc[scenario_order].reset_index()
    )
    selected["label"] = selected["scenario"].map(scenario_labels)

    components.to_csv(datadir / "figure5_component_inputs.csv", index=False)
    selected.to_csv(datadir / "figure5_sensitivity_inputs.csv", index=False)

    fig, axes = plt.subplots(
        2, 1, figsize=(FULL_WIDTH_IN, 7.8),
        gridspec_kw={"height_ratios": [1.0, 1.35]},
    )
    colors = ["#4C78A8" if x >= 0 else "#E45756" for x in components["contribution"]]
    comp_plot = components.iloc[::-1]
    axes[0].barh(comp_plot["component"], comp_plot["contribution"],
                 color=colors[::-1], edgecolor="white")
    axes[0].axvline(0, color="black", linewidth=0.8)
    axes[0].set_xlabel("Weighted contribution")
    axes[0].set_title("Full-model contributions\n(top-ranked LP candidate)",
                      fontsize=10, fontweight="bold")
    axes[0].text(0.01, -0.20, clean_model_label(lp["model_id"]),
                 transform=axes[0].transAxes, fontsize=8, ha="left")

    sens_plot = selected.iloc[::-1]
    bar_colors = ["#59A14F" if x <= 5 else "#F28E2B"
                  for x in sens_plot["lp_rank_among_probiotics"]]
    axes[1].barh(sens_plot["label"], sens_plot["lp_rank_among_probiotics"],
                 color=bar_colors, edgecolor="white")
    for y, value in enumerate(sens_plot["lp_rank_among_probiotics"]):
        axes[1].text(value + 0.8, y, f"{int(value)}", va="center", fontsize=8)
    axes[1].set_xlabel("Best LP rank among probiotic candidates")
    axes[1].set_title("Sensitivity analysis", fontsize=10, fontweight="bold")
    axes[1].set_xlim(0, max(40, sens_plot["lp_rank_among_probiotics"].max() + 6))

    for panel, ax in zip(["A", "B"], axes):
        ax.text(0.01, 0.99, panel, transform=ax.transAxes,
                fontsize=12, fontweight="bold", va="top", ha="left")
        ax.grid(axis="x", color="#D9D9D9", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", labelsize=8)
    fig.subplots_adjust(left=0.40, right=0.97, bottom=0.08, top=0.96, hspace=0.62)
    save_all(fig, outdir / "Figure5")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, default=Path("data/figure_sources"))
    parser.add_argument("--output-dir", type=Path, default=Path("figures"))
    parser.add_argument("--derived-dir", type=Path, default=Path("data/derived"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.derived_dir.mkdir(parents=True, exist_ok=True)

    # Source filenames are reversed relative to the biological content.
    records = [
        raster_panel(args.source_dir / "Figure1A_PCA.png",
                     args.output_dir / "Figure1A_PCA",
                     "A", "Principal-component analysis"),
        raster_panel(args.source_dir / "Figure1B_volcano.png",
                     args.output_dir / "Figure1B_volcano",
                     "B", "Differential-metabolite volcano plot"),
        raster_panel(args.source_dir / "Figure1C_top_metabolites.png",
                     args.output_dir / "Figure1C_top_metabolites",
                     "C", "Top differential metabolites"),
        raster_panel(args.source_dir / "Figure1E_up_enrichment.png",
                     args.output_dir / "Figure1D_downregulated_pathways",
                     "D", "Downregulated pathway enrichment"),
        raster_panel(args.source_dir / "Figure1D_down_enrichment.png",
                     args.output_dir / "Figure1E_upregulated_pathways",
                     "E", "Upregulated pathway enrichment"),
    ]
    pd.DataFrame(records).to_csv(args.derived_dir / "figure1_pathway_panel_mapping.csv", index=False)

    # Figure 2's source composite makes text too small at manuscript width.
    # Issue its three panels separately after cropping the blank regions.
    figure2 = args.source_dir / "Figure2_source.png"
    if figure2.exists():
        records2 = [
            raster_panel(figure2, args.output_dir / "Figure2A_top_metabolites",
                         "A", "Top caffeine-associated metabolites", (120, 35, 2220, 1160)),
            raster_panel(figure2, args.output_dir / "Figure2B_upregulated_pathways",
                         "B", "Upregulated pathway enrichment", (105, 1125, 1325, 2150),
                         [(0, 0, 235, 120), (1080, 0, 1220, 120)]),
            raster_panel(figure2, args.output_dir / "Figure2C_downregulated_pathways",
                         "C", "Downregulated pathway enrichment", (1260, 1125, 2440, 2150),
                         [(0, 0, 220, 120)]),
        ]
        pd.DataFrame(records2).to_csv(args.derived_dir / "figure2_panel_mapping.csv", index=False)
    build_figure3(args.source_dir / "Alcohol_Caffeine_common_metabolites.xlsx",
                  args.output_dir, args.derived_dir)
    root = Path(__file__).resolve().parents[1]
    build_figure4(root, args.output_dir, args.derived_dir)
    build_figure5(root, args.output_dir, args.derived_dir)


if __name__ == "__main__":
    main()
