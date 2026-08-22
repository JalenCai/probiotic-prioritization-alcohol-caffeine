# Publish to GitHub

Target repository: <https://github.com/JalenCai/probiotic-prioritization-alcohol-caffeine>

## 1. Create the empty remote

On <https://github.com/new>, create `probiotic-prioritization-alcohol-caffeine`
under the `JalenCai` account. Set it **Public**. Do **not** add a README,
`.gitignore`, or license — this tree already contains them, and an
auto-generated initial commit would force a merge on the first push.

## 2. Push

The local tree is already initialized, committed on `main`, and pointed at the
remote above.

```bash
git push -u origin main
```

## 3. Tag and archive

After the release checklist is clear:

```bash
git tag -a v1.0.0 -m "Manuscript companion release"
git push origin v1.0.0
```

Create the `v1.0.0` GitHub release, enable the repository in Zenodo
(<https://zenodo.org/account/settings/github/>) **before** publishing the
release so the tag is captured, then take the minted concept DOI and:

- uncomment and fill the `identifiers` block in `CITATION.cff`;
- replace the `[REPOSITORY URL AND DOI TO BE ADDED BEFORE SUBMISSION]`
  placeholder in the manuscript's Data and code availability section.

## Do not commit

Restricted or raw third-party data, animal identifiers, credentials, or
machine-specific paths. Attach approved large reproducibility assets to the
GitHub release, or deposit them in an appropriate data repository and link them
from `docs/DATA_AVAILABILITY.md`.
