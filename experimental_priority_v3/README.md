# Secondary Experimental-Priority Model — Publication Analysis

A clean, deterministic, publication-ready workflow that ranks deployable
probiotic strains by **experimental priority** for initial *in vivo*
proof-of-concept testing.

## What question this answers

The **primary** AI/GEM model ranks gut and probiotic strains by predicted
metabolome-restoration potential against the shared alcohol/caffeine metabolite
signature. In that primary model, *Lactiplantibacillus plantarum* (LP) is **not**
the top metabolome-restoration strain.

This **secondary** model answers a different question: *which deployable
probiotic strain is most justified for immediate proof-of-concept animal testing*
once public host-response evidence, gut-brain-axis relevance, feasibility, and
safety are integrated on top of the primary score.

### Manuscript-safe claim

> LP was not the highest-ranked metabolome-restoration strain in the primary
> model, but it emerged as a top experimental-priority benchmark after
> integrating public host-response evidence, gut-brain-axis relevance,
> feasibility, and safety. Therefore, LP was selected for initial in vivo
> proof-of-concept testing, while direct validation of the top metabolome-ranked
> candidates remains future work.

This pipeline does **not** claim LP is the best overall anti-addiction probiotic
and does **not** use LP to validate the primary AI model.

## Model design

`experimental_priority_score = Σ wᵢ · componentᵢ − penalty_coeff · penalty`

| Component | Weight | Source |
|---|---|---|
| primary_restoration | 0.40 | primary AI/GEM ranker score (preserved baseline) |
| public_host_response | 0.25 | GEO RMA/limma host-response gene-set scoring only |
| gut_brain_axis_plausibility | 0.20 | curated **ordinal** literature (barrier / anti-inflammatory / neuroactive) |
| feasibility_safety | 0.15 | bounded deployability + safety (cannot dominate biology) |
| penalty_uncertainty | −0.15 | weak taxonomy / species-transfer / sparse / missing-public-data / paraplantarum |

All weights, transfer coefficients, gene sets, and evidence-scoring tables are
fixed in `config/` and were declared a priori — none are tuned to move LP into a
target rank.

## Hard guarantees (enforced + audited)

- No wet-lab behavioral, qPCR, molecular, or glial-image outcomes as model inputs.
- No `SANDBOX_NOT_FOR_PUBLICATION` / counterfactual LP-forcing files used.
- No lambda/alpha sweeps, no LP oversampling, no hidden LP bonuses.
- No quantitative effect sizes extracted from figures.
- Literature treated as ordinal/categorical, never raw measurements.
- Baseline primary scores/ranks preserved read-only, never overwritten.
- `Lactiplantibacillus paraplantarum` is never exact *L. plantarum*.

## Run

```bash
# Python with pandas, numpy, scipy, matplotlib, pyyaml
python run_pipeline.py
# tests
python -m pytest tests -q
```

`scripts/02_process_geo_affy.R` performs RMA + limma from raw CEL files when R +
Bioconductor (`affy`/`oligo`/`limma`) and CEL data are available. When they are
not, the pipeline uses the cached RMA/limma contrasts in `data/geo_cache/` and
records GEO provenance in `outputs/audit/`. Missing GEO data is recorded, never
fabricated.

## Layout

```
config/        fixed, versioned weights / transfer rules / gene sets / evidence schema
data/          staged inputs (primary scores, GEO limma contrasts, literature manifest)
data_manifest/ provenance manifests incl. excluded_inputs_manifest.csv
lib/           deterministic taxonomy / scoring / model library
scripts/       00–08 numbered pipeline + 02 R GEO processor
outputs/       tables / figures / reports / audit
tests/         unit tests for every guarantee
```

## Key outputs

- `outputs/tables/experimental_priority_ranking_publication.csv` — full ranking
- `outputs/tables/lp_rank_summary_publication.csv` — LP candidates, before/after
- `outputs/tables/experimental_priority_sensitivity.csv` — all robustness scenarios
- `outputs/reports/experimental_priority_methods_blurb.txt` / `…_results_blurb.txt`
- `outputs/audit/validation_report.json` — every guarantee + checksums

