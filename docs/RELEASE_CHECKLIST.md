# Release checklist

- [ ] Confirm the executed LP dose and production lot.
- [ ] Resolve paired-hemisphere versus separate-animal tissue allocation.
- [ ] Confirm endpoint-specific sample sizes, SD/SEM, tests, effect sizes, and CIs.
- [ ] Add qPCR assay identifiers and resolve beta-actin versus Gapdh.
- [ ] Add complete immunofluorescence markers, antibodies, acquisition, and quantification.
- [ ] Obtain the pathway enrichment tables for vector Figure 1D/E regeneration.
- [ ] Deposit authorized animal-level source data and add accession/DOI.
- [x] Replace the GitHub owner/repository placeholder (`JalenCai/probiotic-prioritization-alcohol-caffeine`).
- [x] Remove machine-specific paths and the local username from committed files.
- [ ] Replace the Zenodo DOI placeholder in `CITATION.cff` and in the manuscript's Data and code availability section (blocked until `v1.0.0` is archived).
- [ ] Confirm third-party licenses and complete `data/external_manifest.csv` checksums.
- [ ] Run tests and figure build in a clean environment.
- [ ] Add the accession-derived GEO contrast cache (or a deterministic fetch/build step) before enabling the full experimental-priority pipeline test suite.
- [ ] Tag `v1.0.0`, archive to Zenodo, then update `CITATION.cff` and manuscript.
