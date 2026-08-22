# Build and QA report — 2026-08-04

- Figure build completed from included source assets.
- Figure 3A–C PDF/SVG text is vector text; all newly drawn labels are 8–12 pt.
- Figure 1A–E and Figure 2A–C are issued as separate full-width panels so their
  source labels are not reduced below the manuscript target.
- PNG exports are 600 dpi; TIFF exports validated with Pillow after lossless
  compression.
- Python sources compile after removing notebook-only shell syntax from the
  primary script export.
- Release validation passed: prohibited sandbox/outcome-informed files absent;
  audit report confirms no wet-lab outcome inputs.
- Experimental-priority taxonomy safeguards: **7 tests passed**.

The complete end-to-end experimental-priority test suite is intentionally not
enabled until the accession-derived GEO contrast cache is provided through a
deterministic retrieval/build step.
