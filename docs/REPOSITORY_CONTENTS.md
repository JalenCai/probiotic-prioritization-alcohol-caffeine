# Publication repository scope

## Included

| Content | Why it belongs in the release |
|---|---|
| Primary model notebook, script export, compact derived inputs, and rankings | Audits the manuscript's metabolome-restoration model and reported candidate ordering |
| Fixed `experimental_priority_v3` code, configs, tests, manifests, rankings, sensitivity tables, and audit reports | Reproduces the separate experimental-priority question without local wet-lab outcomes |
| Figure-generation script, source panels, Figure 3C matrix, transformations, and publication exports | Makes the revised figures traceable and rebuildable |
| Environment files, CI workflow, checksums, license, and citation metadata | Supports clean-environment validation and reuse |
| External-data manifest | Records provenance and prevents unlicensed raw-data redistribution |

## Excluded

| Content | Reason for exclusion |
|---|---|
| `SANDBOX_NOT_FOR_PUBLICATION*`, outcome-informed rankings, and `lp_outcome_informed_feature_matrix.csv` | Post-hoc or leakage-prone analyses are not publication inputs |
| Local behavioral, qPCR, histology, or microscopy outcomes as candidate-ranking features | Would invalidate the wet-lab-independent model claim |
| Restricted third-party raw data and the large regenerable GEO contrast cache | License/size concerns; retrieve by accession or archive separately with checksums |
| Credentials, personal paths, animal identifiers, drafts, decks, caches, and hand-edited intermediates | Privacy, security, and reproducibility risks |

The large GEO contrast cache is the principal remaining code-package gap. It
must be supplied through a deterministic accession-based build/download step or
an archived release asset before enabling the full end-to-end test suite.
