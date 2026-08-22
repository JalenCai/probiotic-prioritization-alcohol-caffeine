# Changelog

## 0.9.1 — 2026-08-21

- Removed machine-specific paths and the local username from the excluded-inputs
  manifests, the primary-model environment record, and the executed notebook.
- Set the real repository URL in `CITATION.cff` and `docs/PUBLISH_TO_GITHUB.md`;
  replaced the invalid DOI placeholder with a commented block to be filled after
  Zenodo archival of `v1.0.0`.
- Expanded the top-level README with scope, claim boundaries, layout,
  reproduction steps, accession-level data availability, citation, and license.
- Regenerated `CHECKSUMS.sha256` to cover the six figure/derived-table artifacts
  that were missing from the previous manifest.

## 0.9.0 — 2026-08-04

- Added full-width, whitespace-trimmed Figure 1A–E and Figure 2A–C panels.
- Corrected the content-based Figure 1D/E pathway direction mapping.
- Rebuilt Figure 3A–C, including the Figure 3C heatmap from its source matrix.
- Added the primary-model audit materials and fixed experimental-priority v3 tree.
- Added release validation, CI, provenance, licensing, and citation scaffolding.
