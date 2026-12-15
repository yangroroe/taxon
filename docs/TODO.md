# Known issues, not yet fixed

From the branch review of 2026-12-15. None of these stops a working install; all were deliberately
deferred rather than missed. Any collaborator may pick one up — see the contributing section of
`README.md`.

## Documentation

- `plugins/taxon/skills/pbmc-pipeline/new-dataset.md:27` says another tissue's marker file goes in
  `pipeline/markers/` — wording left over from the old `<ROOT>/pipeline` layout. Should be
  `<pipeline_dir>/markers/`.
- `setup.md` writes `<pipeline_dir>`-style brackets where `SKILL.md` uses `${user_config.pipeline_dir}`.
  `SKILL.md` now explains the convention, but the two styles still sit side by side.
- `README.md`'s pre-PR `claude plugin validate` commands have no `cd` into the clone and do not pass
  `--strict`, which the CLI documents as the CI mode. Both manifests already pass `--strict`.

## Environment

- `env/environment.min.yml` carries no warning inside the file itself. The omission of the pip-only
  `harmonypy` and `torch` is documented in `PROVENANCE.md`, but someone running
  `conda env create -f env/environment.min.yml` directly meets a confusing `ModuleNotFoundError`
  instead. A two-line `#` header would close it — note that `conda env export` overwrites it.
- `env/environment.min.yml` line 35 still has a `prefix:` pointing at the environment's absolute path on
  monster2. Conda ignores it with a warning; cosmetic.

## Code

- `markers/umap-reference/umapReference.py` lines 75-92 hardcode absolute dataset paths for nine
  datasets, so only the account that wrote them can run it — while `README.md` invites colleagues to add
  `markers/umap-reference/layout/*.csv`, which is exactly what this script generates. Not covered by
  `scripts/check_docs.sh`, which scans documents, not code.

## Still to do

- Task 8 of `docs/superpowers/plans/2026-12-15-taxon-plugin.md`: one colleague installs the plugin
  unaided, following `README.md` with no help, and whatever they had to guess gets written back into the
  README. Not done.
- No collaborators have been added to the repository yet.
