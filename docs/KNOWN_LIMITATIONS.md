# Known limitations before v1.0.0

- Figure 1D/E are high-resolution raster-source panels, not fully vector plots,
  because the underlying enrichment-result table was not available.
- The full 405-row caffeine secondary-analysis input and its row-level
  provenance are not included. The current `primary_model/data/caffeine1.csv`
  contains only ten selected metabolites and a fold-change column, so it must
  not be described as the complete Song Supplementary Table S4 derivation.
- Figure 6 requires original behavioral plot exports and animal-level source
  data; enlarging the existing composite would not restore information.
- Figure 7 requires complete microscopy channels, assay metadata, and
  animal-level quantification; the existing upper slice area is not a valid
  immunofluorescence result.
- The primary executed notebook reports one study ID, so its validation is
  internal rather than independent cross-study validation.
- Full experimental-priority reproduction awaits the GEO contrast cache or a
  deterministic accession-based build step.
- The full model's LP prioritization is sensitive to evidence removal: the best
  LP rank falls to 36 without curated literature or under the primary+GEO-only
  scenario, and to 17 when LP-specific evidence or GSE74988 is removed. The
  manuscript must report this conditional robustness rather than claiming LP
  remains top-five in every sensitivity scenario.
