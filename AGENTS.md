# AGENTS.md

## Scope
- These instructions apply to the entire repository.

## Development
- Use the latest stable Julia release.
- From the repo root, instantiate once with `julia --project -e 'using Pkg; Pkg.instantiate()'`.
- After dependency changes, keep the environment in sync with `julia --project -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'`.
- While iterating, run focused tests with `julia --project=test test/runtests.jl <test file name>...`.
  - Example: `julia --project=test test/runtests.jl w90/win.jl`.
- This repo uses separate projects for `test` and `docs`; use the matching `--project` flag when needed.

## Testing
- Run the full package test suite from the repo root with `julia --project -e 'using Pkg; Pkg.test()'`.
- If you change docs content or public APIs, also verify the docs build with `julia --project=docs docs/make.jl`.
- In tests, call non-exported APIs with module qualification, for example `WannierIO.write_HH_R_dat(...)`.

## Test data
- Tests read their input files from
  [WannierDatasets](https://huggingface.co/datasets/atomology/WannierDatasets),
  as the lazy artifacts of `test/Artifacts.toml` (`artifact"Si2_valence/Si2_valence.amn"`
  with `using LazyArtifacts`). Do not bundle data files in this repository; a
  few lines written inside the test, or a synthetic array, are fine.
- A reader or writer for a new file format gets a dataset with a real file
  there first, then its test. The `AGENTS.md` of that repository says what a
  dataset ships, how to make one and how a release is uploaded.
- A download URL names a commit of the `artifacts` branch of that repository,
  `…/resolve/<commit>/<name>.tar.gz`, never the branch: a URL through the
  branch would serve another tarball after the next dataset release and fail
  the hash check.
- WannierIO.jl and Wannier.jl bind the same version of a dataset: when a
  binding changes here, change it in `Artifacts.toml` of Wannier.jl too.
- To test against a local checkout of the datasets, enable the
  `artifact_str` override at the top of `test/runtests.jl`.

## Code Style
- Use 4 spaces for indentation.
- Keep implementations small and type-stable where practical.
- Prefer explicit, readable linear algebra.
- Update docstrings and docs pages when changing public APIs in `src/`.
- Add or update tests for behavior changes, including edge cases for dimensions/units/conventions.
- If a local variable has the same name as a keyword argument, Julia lets you omit the keyword name in the call, for example `foo(x; y)`.

## PR checklist
- Recommended PR title format: `<short summary>`
- Ensure CI-equivalent checks pass locally:
  - Package tests
  - Docs build when docs/public APIs changed
- Keep changes focused; avoid unrelated refactors in the same PR.
- Summarize user-visible API changes in PR description and update README/docs examples when relevant.
- Confirm examples and snippets still run when changing user-facing API behavior.
