# Probiotic prioritization across alcohol and caffeine exposure

Companion code, compact derived data, and figure builds for the manuscript
*"Identifying Shared Metabolomic Signatures Across Alcohol and Caffeine Exposure
and Prioritizing Probiotic Candidates via Genome-Scale Modeling."*

This repository is an auditable companion to the manuscript. It contains the
manuscript-figure build, compact figure source data, the primary analysis
notebook and its script export, and the fixed, wet-lab-independent
experimental-priority pipeline.

> **Status:** `v0.9.1` release candidate. See
> [`docs/RELEASE_CHECKLIST.md`](docs/RELEASE_CHECKLIST.md) for the items that
> must close before `v1.0.0` is tagged and archived.

## What this study does

A staged discovery → prioritization → proof-of-concept design:

1. **Metabolomics.** Public fecal untargeted metabolomics from an
   alcohol-exposed rat model and a caffeine-induced sleep-restriction mouse
   model are analyzed separately and intersected, yielding nine directionally
   concordant shared metabolites and convergent lipid-, amino-acid-,
   nucleotide-, and energy-related pathway themes.
2. **Primary model** (`primary_model/`). Strain-level metabolic capabilities are
   derived from AGORA2 genome-scale reconstructions simulated in COBRApy under
   the AGORA Western-diet medium, combined with empirical strain–metabolite
   labels, and used to train a supervised pairwise ranker over predicted
   **metabolome-restoration potential**.
3. **Secondary experimental-priority model** (`experimental_priority_v3/`). A
   separate, fixed-weight score answers a *different* question: which
   *deployable* strain is most justified for immediate in vivo
   proof-of-concept testing, once public host-transcriptomic evidence,
   gut-brain-axis plausibility, feasibility/safety, and an uncertainty penalty
   are layered on top of the primary score.
4. **Proof of concept.** *Lactiplantibacillus plantarum* (LP) was evaluated in a
   caffeine-exposure mouse model. Those animal-level outcomes are **not** in
   this repository (see [Data availability](#data-availability)).

### Claim boundary — please read before citing

The two models answer different questions and must not be conflated.

- The primary restoration ranking prioritized **Akkermansia** strains overall
  and **Bifidobacterium animalis** among probiotic-deployable candidates.
- **LP is not the top metabolome-restoration strain in the primary model.** It
  emerged as the top *experimental-priority* candidate among probiotic-deployable
  strains in the secondary model, which is why it was chosen for initial
  proof-of-concept testing.
- The wet-lab work therefore **does not validate the primary model**. Direct
  testing of the top metabolome-ranked candidates remains future work.
- The LP experimental-priority rank is **conditionally** robust: the best LP
  rank falls to 36 without curated literature or under the primary+GEO-only
  scenario, and to 17 when LP-specific evidence or GSE74988 is removed. See
  `experimental_priority_v3/outputs/tables/experimental_priority_sensitivity.csv`
  and [`docs/KNOWN_LIMITATIONS.md`](docs/KNOWN_LIMITATIONS.md).

Nothing here is a therapeutic claim. Predicted flux capability under a defined
medium is not in vivo production, colonization, or clinical benefit.

## Repository layout

| Path | Contents |
|---|---|
| `primary_model/` | Executed notebook, script export, compact derived inputs, and the frozen restoration rankings |
| `experimental_priority_v3/` | Fixed configs, deterministic pipeline (`run_pipeline.py`, `scripts/00`–`08`), library, manifests, ranking and sensitivity tables, audit reports, tests |
| `figures/` | Publication exports (PDF/SVG vector-first, 600-dpi PNG, LZW TIFF) |
| `data/derived/` | Figure input tables, including the Figure 3C matrix and its transformation |
| `data/figure_sources/` | Source panels used by the figure build |
| `docs/` | Repository scope, data availability, known limitations, QA and release checklists |
| `scripts/` | `build_manuscript_figures.py`, `validate_release.py` |
| `environment/` | Pinned dependency ranges for a clean-environment rebuild |

[`docs/REPOSITORY_CONTENTS.md`](docs/REPOSITORY_CONTENTS.md) records what is
included, what is excluded, and why.

## Reproduce

```bash
python -m pip install -r environment/requirements.txt
python scripts/build_manuscript_figures.py
python scripts/validate_release.py
python -m pytest experimental_priority_v3/tests/test_taxonomy.py -q
```

`scripts/validate_release.py` enforces the publication guarantees: no
`SANDBOX_NOT_FOR_PUBLICATION` or outcome-informed files present, required figure
and audit artifacts non-empty, `wetlab_outcomes_used_as_model_inputs == false`,
and the frozen sensitivity ranks unchanged. CI runs the same steps
(`.github/workflows/reproducibility.yml`).

The full end-to-end `experimental_priority_v3` suite is intentionally **not**
enabled until the accession-derived GEO contrast cache is supplied through a
deterministic retrieval step. `scripts/02_process_geo_affy.R` performs RMA +
limma from raw CEL files when R/Bioconductor and CEL data are available.

Reproducibility notes:

- All newly drawn figure text is ≥ 8 pt at a 7.2-inch manuscript width.
- Figure 4 is regenerated from the frozen primary ranking tables.
- Figure 5 is regenerated from the frozen v3 configuration and sensitivity
  table; it must not be replaced by the older six-component diagnostic.
- Figure 1D/E remain full-width, whitespace-trimmed raster-source panels because
  the underlying pathway enrichment table was not available.
- `CHECKSUMS.sha256` covers every tracked file for integrity verification.

## Frozen model configuration

The v3 experimental-priority score is
`Σ wᵢ · componentᵢ − 0.15 · penalty_uncertainty`, with four positive components:

| Component | Weight |
|---|---|
| primary_restoration | 0.40 |
| public_host_response (GEO RMA/limma only) | 0.25 |
| gut_brain_axis_plausibility (ordinal literature) | 0.20 |
| feasibility_safety (bounded) | 0.15 |

In the full model the top-ranked LP candidate is
`M_Lactobacillus_plantarum_subsp_plantarum_ATCC_14917` — rank 1 among
probiotic-deployable candidates, rank 6 overall. WCFS1 is rank 11 among
probiotic-deployable candidates after experimental-priority scoring. All
weights, transfer coefficients, gene sets, and evidence-scoring tables live in
`experimental_priority_v3/config/` and were **declared a priori**; they are not
tuned to move LP. The manuscript and Figure 5 use these frozen values.

## Data availability

Primary datasets are public and are **not** redistributed here; retrieve them by
accession. See [`docs/DATA_AVAILABILITY.md`](docs/DATA_AVAILABILITY.md) and
`data/external_manifest.csv`.

| Resource | Accession / identifier |
|---|---|
| Alcohol fecal metabolomics | National Microbiology Data Center `NMDCX0000138` |
| Caffeine fecal metabolomics | Song et al. 2022, [10.3390/ijms232314837](https://doi.org/10.3390/ijms232314837), incl. the published differential-metabolite supplement |
| Host transcriptomics | NCBI GEO [`GSE74988`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74988), [`GSE87368`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87368) |
| Empirical training labels | Metabolomics Workbench `ST001688` (Project `PR001074`), [10.21228/M8W11P](https://doi.org/10.21228/M8W11P) |
| Strain reconstructions | AGORA2 (record version and retrieval; not assumed redistributable) |

Animal-level behavioral, qPCR, and microscopy data are **not** included. They
will accompany the final release or be deposited in a suitable repository and
linked here once authorized. Figure images alone are not sufficient underlying
data.

## Citation

Cite the accompanying manuscript. Machine-readable metadata is in
[`CITATION.cff`](CITATION.cff).

A Zenodo DOI has **not yet been minted**. It will be created by archiving the
`v1.0.0` tag; `CITATION.cff` and the manuscript data-availability statement will
be updated at that point.

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md). Open an issue before changing
scientific assumptions, source-data mappings, or model weights. Changes must
preserve the wet-lab-exclusion guarantees and pass the release checker and
taxonomy tests.

## License

[MIT](LICENSE) © 2026 Jalen Cai. Third-party data retrieved by accession remain
under their original licenses.
