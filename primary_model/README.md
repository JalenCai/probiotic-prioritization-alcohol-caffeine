# Primary metabolome-restoration model

`notebooks/Probiotics_Primary_Model.ipynb` is the archived executed analysis.
`code/lacsef_probiotics.py` is its script export with notebook shell syntax
removed. Compact derived inputs and outputs needed to audit the rankings are
included.

Before final release, refactor the notebook into a parameterized command-line
pipeline, remove any machine-specific paths, add a clean-environment test, and
replace third-party raw data with accession/download manifests and checksums.

The current executed notebook reports one study ID; its cross-validation must
therefore be described as internal validation, not independent cross-study
validation.
