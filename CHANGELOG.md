# Pipeline changelog

Changes to `cellPipe.py`, `markers/`, `templates/`, `env/` and the skill in `plugins/taxon/`. Newest first; one line per change, with its commit.
Add an entry with every change (see SKILL.md). Dataset scripts (`<collection>/<ds>/...`) are not in this repo: note their
required edits here when a pipeline change needs them.

## 2026-12-16
- **Installed plugins are copies, not live views of the clone - `version` is the update key.** Found while checking why the running skill differed from the repository: installing from a local-path marketplace still copies `plugins/taxon/` into `~/.claude/plugins/cache/yylim/taxon/<version>/`, and the session reads the skill from that copy. The 15 Dec install was pinned at 16:59, so seven of the eight plugin files were stale, including the background command with the non-existent `~/datasets/pbmc/<ds>/annot` path and the removed processed-object step - the whole of that day's review fixes were absent from the skill actually in use. `claude plugin update` compares version strings only: with the version unchanged it reports "already at the latest version" and keeps the old copy, so `git pull` alone never updates the skill. `plugin.json` version 0.1.0 -> 0.2.1; the installed copy is now byte-identical to the working tree (`diff -rq`), and the three config values survive an update untouched. `setup.md` section 2 replaced the single `git pull` with the three commands and states which files each one updates; `CLAUDE.md` now requires a version bump with every change under `plugins/taxon/`. Stale `0.1.0` and `0.2.0` cache directories remain and can be removed with `claude plugin prune`. No change to `cellPipe.py`, `markers/` or `templates/`.
- Stale wording: `SKILL.md` and `setup.md` said "the four config values"; there have been three since `processed_dir` was removed.

## 2026-12-16
- **The `pbmc-pipeline` skill is replaced by nine stage skills**, each invocable by name:
  `run0_setup`, `run0_cleanH5ad`, `run1_QC`, `run1_annot_harmony`, `run1_annot_subcluster`,
  `run1_annot_claudeLabel`, `run2_annot_UMAP`, `query`, `summary`. Each covers one stage, checks the
  previous stage's output before doing anything, reports every setting it changes as `name: old -> new`,
  and appends to a per-dataset decisions log. Pages used by more than one stage move to
  `plugins/taxon/shared/` (`annotation.md`, `figures.md`, `server-rules.md` unchanged; `setup.md`
  becomes `install.md`; new `pipeline-basics.md` and `logging.md`), so each rule exists once.
  `check_install.sh` moves to `scripts/`. Every `annot.py` setting now has exactly one owning skill.
  **Subclustering is explicitly optional**: `run1_annot_subcluster` gives one of three verdicts per
  cluster and recommends a split only on clearly mixed evidence, saying so when a lightly contaminated
  cluster does not need one. `INTEGRATE_BY = "patient"` is the default and is not re-asked per dataset.
- **New per-dataset decisions log**, `<collection>/<ds>/<ds>.claude.decisions.log`, appended by every
  skill in the format `cp.setup_logger` produces, kept separate from the pipeline logs so each line of
  those stays tied to a `cellPipe` commit. The new `summary` skill reads both and reports time per
  stage, the cutoffs as finally set, samples dropped with reasons, the integration and clustering
  choices, whether subclustering happened, the annotation outcome, the final counts, the seeds and
  `N_THREADS`, and the `cellPipe` commit of each run. It never guesses: anything absent is `not recorded`.
- **`templates/annot.template.py`: two changes.** Every run now logs the seeds in force, read from the
  `cellPipe` function signatures rather than hardcoded, beside `N_THREADS`. RUN 2 asserts
  `cp._is_raw_counts(adata.X)` immediately before writing the final object and raises if it fails -
  previously the final `annot.h5ad` was written with no raw-count check at all. No `SEED` setting was
  added to USER INPUT: PCA and Harmony use 0 while neighbours, UMAP and Leiden use 42 by design, and
  collapsing them would change every existing dataset's results. **Dataset scripts already generated do
  not gain either change** and keep their current behaviour until regenerated; `run2_annot_UMAP` checks
  the saved object read-only for exactly that reason.
- **The marketplace is renamed `yylim` -> `oylab`.** The plugin is still `taxon`, so skills are
  unchanged at `/taxon:<name>`; only the install and update strings become `taxon@oylab`. Anyone
  installed under the old name reinstalls once, because `pluginConfigs` is keyed by it.
- `README.md` corrected: it claimed the plugin "loads in place" from the clone, which is wrong. The
  install copies `plugins/taxon/` into `~/.claude/plugins/cache/<marketplace>/taxon/<version>/` and the
  session reads the skills from that copy, so updating takes `git pull`, `marketplace update` and
  `plugin update`, and `plugin update` only re-copies when `version` changed.
- New guards: `scripts/check_skills.sh` (per-skill cross-cutting rules and stage content, matched as
  families of phrasing, with `--skill` and `--complete`) and `scripts/check_template.sh` (the two
  template changes, checked by position in the file). `scripts/check_docs.sh` follows the new layout,
  derives the marketplace name from `marketplace.json`, and fails on any stale install string. No change
  to `cellPipe.py`, `markers/` or `templates/0raw.template.py`.

## 2026-12-15
- **Repository history rewritten on 2026-12-15.** Every commit hash changed. Commit hashes recorded in pipeline logs produced before this date, and those cited in entries below, no longer resolve in this repository; the code they refer to is unchanged and is still reachable by date and entry. Commits are authored under the GitHub handle `yangroroe`; a repository-local `user.name` / `user.email` keeps it that way, so check `git config user.email` in a fresh clone before committing.
- Processed-object copy removed from the plugin (user decision): `annot.py` RUN 2 no longer copies the final object anywhere. `templates/annot.template.py` loses `PROCESSED_H5AD` and the `shutil.copy2` call (and the now unused `shutil` import), and the `<processed_dir>` placeholder is gone from both templates. `plugin.json` drops the `processed_dir` userConfig option, leaving three: `pipeline_dir`, `datasets_root`, `python`. SKILL.md, setup.md, figures.md, new-dataset.md, workflow-prompts.md, CLAUDE.md and README.md no longer mention a processed folder. **Dataset scripts already generated keep their own copy step and are unchanged**; only newly generated scripts omit it, and a script that needs the copy can set it in its own USER INPUT block. Each dataset's outputs now stay in its own `annot/` folder. No change to `cellPipe.py` or `markers/`.
- Documents made role-neutral (user request): no individual is named anywhere in the repository. `marketplace.json` and `plugin.json` identify the owner by GitHub handle; README refers to "the maintainer". The README's succession section is removed, and the design and plan records under `docs/superpowers/` are no longer carried in the repository. `scripts/check_docs.sh` gained a condition that fails on a two-word personal name used as the operator, on possessive references to one person's home or account, and on language about anyone leaving; self-tested on five probes.
- Config is stated once, and the placeholder convention is now explicit (user question): `README.md` and `setup.md` say the config values are given once in the install command, stored in the installer's own `~/.claude/settings.json`, and read by Claude in every session afterwards - nobody states a path again. Probed and found that `${user_config...}` is substituted in `SKILL.md` ONLY; in a reference document it renders literally, which is worse than writing the path, so `SKILL.md` now states that the reference documents' `<pipeline_dir>` / `<datasets_root>` / `<PY>` brackets mean those configured values and must never be echoed back to the user in a command. `scripts/check_docs.sh` gained a condition failing on any `${user_config...}` outside `SKILL.md`, self-tested.
- Review fixes before the first colleague install: the background command in `SKILL.md` still said `cd ~/datasets/pbmc/<ds>/annot` with a hardcoded interpreter - the one command a colleague pastes - now `${user_config.datasets_root}/<collection>/<ds>/annot` and `${user_config.python}`. The clone check now runs `git fetch --quiet` before `git status -sb`: without a fetch, `status` compares HEAD against a cached `origin/...` ref and never reports a clone that is behind, which was the only mechanism meant to catch silent divergence. `check_install.sh` rejects a `pipeline_dir` outside your own home (a complete checkout belonging to someone else passed every file test before) and takes the expected `layout/` count from `git ls-files` instead of a hardcoded 12, so adding a layout CSV no longer makes the check fail for everyone. `check_provenance.sh` takes the interpreter as an argument or from `$CONDA_PREFIX` and names it in the output, so it can verify a rebuild instead of always checking one person's environment. `scripts/check_docs.sh` now scans README.md and CLAUDE.md as well as the skill, matches `~/` paths and any spelling of the old layout rather than the one string the spec quoted, derives the valid `user_config` keys from `plugin.json`, and flags text naming one person; all four conditions self-tested. `CLAUDE.md` and `figures.md` no longer name one person as the operator. `mkdir` moved before the install, since the config options are typed as directories. No change to `cellPipe.py` or `markers/`.
- `README.md` added for colleagues (user request): prerequisites, the four install commands, what each `userConfig` value means, `git pull` as the only update action, where results go, contributing and review, and the pre-PR checks. `SKILL.md` gains one instruction: run `git status -sb` on the clone before pipeline work, report a clone that is behind or dirty, never pull on the user's behalf, and keep one dataset to one `cellPipe` commit. `scripts/check_docs.sh` now also fails if `README.md` is missing or lacks the install command. No dataset script edits.
- Skill paths are now per-user (user decision): `SKILL.md` and `server-rules.md` read the four `userConfig` values (`${user_config.pipeline_dir}` and friends) instead of hardcoding one person's home, so there is no longer any step that rewrites paths in an installed copy. `SKILL.md`'s dataset layout corrected from the non-existent `datasets/pbmc/<dataset>/` to `<datasets_root>/<collection>/<ds>/` with the six live collections named. `server-rules.md` uses `ps -u $(whoami)` and "outside your own home". `setup.md` rewritten as clone-and-configure, with its version list replaced by a pointer to `env/PROVENANCE.md`, and the "keeping the bundle current" section dropped. `figures.md`, `new-dataset.md` and `CLAUDE.md` repointed at `templates/` and the new skill path. New `scripts/check_docs.sh` fails on a foreign absolute path, an unknown `user_config` key (which would render literally into instructions, something `plugin validate` never checks) or a stale layout or bundle reference. No change to `cellPipe.py` or `markers/`; no dataset script edits.
- Repository restructured as a Claude Code marketplace and plugin (user decision): `.claude-plugin/marketplace.json` (marketplace `yylim`) at the root, plugin `taxon` at `plugins/taxon/`, and the skill moved to `plugins/taxon/skills/pbmc-pipeline/` so the command is `/taxon:pbmc-pipeline`. `bundle/` is deleted: its `cellPipe.py` lagged the live file by 235 lines and three weeks, and its `umap-reference/` never held `layout/` at all. The templates were not copies and moved up to `templates/` as the only version. `plugin.json` declares `userConfig` options and no hooks. New `skills/pbmc-pipeline/check_install.sh` verifies a pipeline folder is complete, including that `layout/` holds all 12 CSVs. No change to `cellPipe.py` or `markers/`; no dataset script edits.
- Environment provenance recorded in `env/` (user request): `requirements.lock.txt` (`pip freeze`, 179 packages), `environment.yml` (full `conda env export`, build strings pinned, own `pip:` section), `environment.min.yml` (`--from-history`, portable but conda-declared only — `harmonypy` and `torch` are pip-only and absent from it), and `PROVENANCE.md` (OS AlmaLinux 8.10, kernel 4.18.0-553.148.1.el8_10, conda 26.1.1 with no mamba, pip 26.2.2, Python 3.13.16, apptainer 1.5.2-1.el8 available but unused by this pipeline, key package versions). `env/check_provenance.sh` fails if the lock file and the live environment drift apart. Regenerate all four and add a line here whenever the environment changes. No dataset script edits.

## 2026-12-09
- Figure 0 label colours (user request): `plot_umaps` draws labels of any `labelled` column in their dot colour. Before, `annot_palette` returned None for author cell types (not in the marker vocabulary), so labels were black while the dots used scanpy default colours; now such columns get the scanpy default (`default_20` / `default_28` / `default_102`) as explicit colours used for dots and labels (dot colours unchanged).
- Figure 0 lineage-family colours (user request): new `AUTHOR_L1_PATTERNS` + `author_l1()` map each author label to an L1 family by name; `annot_palette` takes optional `l1_map=None` (default unchanged); `plot_author_annotation` passes the family palette, so related author types are shades of one colour (NK orange, B blue, T4 green, T8 red, ...). Labels stay on the median-anchored dot-and-line layout (inline centred labels overlap with 60+ types). No dataset script edits; figure 0 changes on the next RUN 1 (SUBCLUSTER = False) or a re-plot. figures.md updated (figure 0 section; legend wording corrected: labelled columns do get a legend). Tested on synthetic AnnData and a Gracia26.SCGT00 figure 0 re-plot to a `_fixed.png` file. Committed in fe714dd.

## 2026-11-26
- annotateClust accepts flag `cycling` (user decision: proliferating clusters keep their marker-file cell type and are marked in annotFlag; not discarded). Committed in fe714dd.

## 2026-11-18
- Atlas support (user decision: the atlas annot.py runs the same steps as the individual datasets, with names set in the script): `computeQC` takes optional `keepCols=None`, a list of extra obs columns kept on top of `obs_keep` (default `None` = unchanged; plain `computeQC` drops everything outside `META_STD_EXT`; the atlas passes `["annotL1", "annotL2", "dataset"]`, the per-dataset labels + dataset carried by its 0raw); `annotateClust` takes optional `confCol=None, flagCol=None` (default: derived from `l2` as before, so `annotConf` / `annotFlag`; pass them when `l2` does not end in `L2`, e.g. `annotL2_atlas`). No change for the individual datasets. `computeQC` also logs a WARNING when `obs_keep` / `keepCols` contains a column that a later step writes (`DOWNSTREAM_KEYS`: clustR3, clustR3sub, annotL2, annotL1, annotConf, annotFlag, qc_std), so a clash with `clustNmarkers` / `subclustNmarkers` / `annotateClust` is visible. `annotateClust` logs a WARNING listing the label / conf / flag / `qc_std` columns it overwrites when they already exist in `obs` (expected when RUN 2 is repeated; a reminder to pass other names when they hold other labels). `annot.template.py` defines `L2_COL, L1_COL, CONF_COL, FLAG_COL` (defaults `annotL2`, `annotL1`, `annotConf`, `annotFlag`) and uses them in the annotateClust call, the subclustering guard, `UMAP_COLORS` / `FIG3_COLORS`, `labelled` and the dotplot, so an atlas script differs only in those four names (no change in behaviour for existing datasets; their scripts are unchanged). Bundle copy of cellPipe.py updated.

## 2026-11-02
- Figures 1-3 re-plotted with the new layout (RUN 2 rerun, same colours / legends / titles as Perez22.UCSF) for Kock25.AIDA, Terekhova23.ABF300, Yazar22.OneK1K, Yazar22.OneK1K_noscale, Yazar22.OneK1K_pc15 (each also rewrote its final annot.h5ad and the datasets_processed copy). Terekhova26 not annotated yet; Su20 untouched. CLAUDE.md / new-dataset.md describe the title and legend rules.
- Title correction (user request): only integrated panels name the integration. Figure 1 title is `unintegrated` again; figure 2 keeps `integrated (Harmony on <INTEGRATE_BY>)`; figure 3 title is `<ds> final (lowQual/doublet removed)` and its integrated row's panel titles read `integrated (Harmony on <INTEGRATE_BY>): <col>`. annot.py edit in the template + 7 healthy dataset scripts.
- Legend patient counts (user request): `plot_umaps` legends of batch / sex / ethnicity read `F (nPatient = 80)` (new `count_cols=COUNT_COLS` argument; patients counted from the `patient` column). The batch count is removed from the batch panel title and from the figure 1 title (`unintegrated (Harmony integrates by <INTEGRATE_BY>)`). annot.py edit in the template + 7 healthy dataset scripts; bundle copy refreshed.
- Figure titles (user request): the patient panel title shows the count (`patient (99 patients)`, like batch), and every figure title names the integration variable: figure 1 `unintegrated (N batches; Harmony integrates by <INTEGRATE_BY>)`, figure 2 unchanged (`integrated (Harmony on <INTEGRATE_BY>)`), figure 3 `<ds> final, integrated by <INTEGRATE_BY> (lowQual/doublet removed)`. annot.py edit only (template + the 7 healthy dataset scripts; Su20 untouched).
- Silenced scanpy/anndata `ImplicitModificationWarning` (harmless view-to-copy notice from the colour setup in `sc.pl.embedding`) with a `warnings.filterwarnings` next to the existing one at the top of `cellPipe.py`; bundle copy refreshed. Import-checked only.
- UMAP figure clean-up (user request): figures 1 / 2 now plot `UMAP_COLORS = [annotL2, clustR3, patient, batch, sex, ethnicity]` (2x3), figure 3 is 2x2 with `FIG3_COLORS = [annotL1, annotL2]` (new setting; replaces the inline `fig3` logic; row 1 unintegrated, row 2 integrated). `plot_umaps`: points of patient / batch / sex / ethnicity are shuffled (`SHUFFLE_COLS`, `SHUFFLE_SEED`), sex colours F pink `#ff69b4` / M navy `#000080` (`SEX_COLORS`, `COLUMN_PALETTES`), categories > 60 (`LEGEND_MAX`) get no legend (colours cycle `default_102` if > 102), other legends use as many columns as fit the panel height (max `LEGEND_MAX_COLS` = 4); `LEGEND_2COL_MIN` removed; `max_patients` default is now `None` (no patient skip; `MAX_PATIENTS_PLOT` constant kept but unused by the scripts). Dataset scripts edited (`UMAP_COLORS`, `FIG3_COLORS`, fig3 call only): Kock25.AIDA, Yazar22.OneK1K, Yazar22.OneK1K_noscale, Yazar22.OneK1K_pc15, Terekhova23.ABF300, Terekhova26, Perez22.UCSF; Su20 untouched. Figures change on the next RUN 2. Bundle copy and template refreshed. Tested on synthetic data only. Not committed yet.
- Removed the composition plot (user decision): `plot_composition` deleted from `cellPipe.py` and from the bundle copy; annot.py RUN 2 no longer writes `<ds>.annot.plot.composition.png`, and the `GROUP_BY` / `GROUP_ORDER` settings (used only by it) are gone from the User Input block. Dataset script edits done (call + both settings removed, nothing else changed): Kock25.AIDA, Yazar22.OneK1K, Yazar22.OneK1K_noscale, Yazar22.OneK1K_pc15, Terekhova23.ABF300, Terekhova26, Perez22.UCSF, Su20; a script not edited would stop at the end of RUN 2 with `AttributeError`. Existing `*.plot.composition.png` files are left in place. CLAUDE.md function list, SKILL.md step 5, new-dataset.md, workflow-prompts.md, `annot.template.py` updated. Checked with `py_compile` and an import of `cellPipe` only (no data). Not committed yet.

## 2026-10-30
- Rule (user decision): when asked "Which clusters require subclustering? Give `SUBCLUSTER_RES`", Claude edits `annot.py` directly: `SUBCLUSTER = True` and `SUBCLUSTER_RES` (`RUN` stays 1, `py_compile`, run command given; the user still runs it). Was: Claude only gave the dict and the user set both. annotation.md ("Subclusters"), workflow-prompts.md (Stage 2 / Stage 3), SKILL.md step 4. No dataset-script edit needed. Not committed yet.
- Literature check removed (user decision): `markers/literature_check.py` and its bundle copy deleted; the "Unclear clusters or genes" section of annotation.md no longer searches papers (closest label at low confidence, genes and % in `evidence`, user decides on marker-file edits), SKILL.md step 4, setup.md and the "Literature check" prompt in workflow-prompts.md updated. `umap-reference/` stays. No dataset script needs an edit. Commit: not committed yet.
- Rule (user decision): `0raw.py` metadata is taken from the rawData metadata CSVs and h5ad `obs` (then the old dataset folder) BEFORE any barcode parsing; barcode parsing only when it is a good assumption (plausible batch count, matches the paper); the batch choice is always stated to the user at set-up; no batch information = `"NIL"`; same for timepoint / subtype and other fields (use the file, else `"NIL"`); one `*_batch.csv` / `*_batchOBS.csv` per dataset in `rawData/`. CLAUDE.md (new section "Metadata sources for `<ds>.0raw.py`", `batch` contract line), `new-dataset.md` step 3. Dataset script edit: `Perez22.0raw.py` still builds `batch` from the 84 barcode suffixes (10x libraries): change to `Processing_Cohort` from `rawData/Perez22_raw_batchOBS.csv`. Other 0raw scripts: check against the new `*_batch*.csv` files. Commit bfe94b7.
- Skill `workflow-prompts.md`: answering the Stage 2 prompt now also means suggesting a resolution per cluster and annotating `<ds>.claude.output.csv` directly for the unsplit clusters, without asking for a go-ahead (user decision); after a subclustering pass Claude adds and annotates the new subcluster rows. Docs only. Not committed yet.
- annot.py / template: the QC cutoff comments now state the comparison and that it is inclusive (`# keep cells with nCount >= minCount (min UMI per cell, inclusive)`, `<=` for `max*`; header line says all six are inclusive). Comments only, no behaviour change (`_qc_pass` already used `>=` / `<=`). Edited in Kock25.AIDA, Perez22.UCSF, Terekhova23.ABF300, Terekhova26, Yazar22.OneK1K, Yazar22.OneK1K_noscale, Su20 and `annot.template.py`. Not committed yet.

## 2026-10-29
- UMAP figures: `plot_umaps` draws the legend of any unlabelled column (batch, patient, ...) with more than `LEGEND_2COL_MIN` (new module constant, 15) entries in 2 columns (was 2 columns for patient only), so a 75-pool batch legend no longer runs into the panel below. Figures 1 / 2 stay 2 rows x 3 (`UMAP_COLORS` ends with `clustR3`, `UMAP_EXTRA_ROW = []`). Dataset script edit: `Yazar22.OneK1K.annot.py` still had the old 3 / 2 / 1 layout (`UMAP_EXTRA_ROW = ["clustR3"]`): changed to the 2x3 form; its figure1 / figure2 are redrawn by the next RUN 2. Su20 keeps its extra row (clustR3, timepoint) on purpose. Bundle copy refreshed. Tested on synthetic data only. Not committed yet.
- `plot_author_annotation` logs which embedding figure0 was drawn on (`Drawn on the author UMAP` or `Drawn on the Harmony UMAP: no X_umap_author in obsm`), so a silent fallback to the Harmony UMAP is visible. The order is unchanged: `X_umap_author`, else Harmony UMAP, else `X_umap`. No dataset-script edit needed. Bundle copy refreshed. Tested on synthetic data only. Not committed yet.
- Author embeddings in `0raw.h5ad`: `umapHarmony` already renames an existing `X_pca` / `X_umap` to `*_author` and figure0 prefers `X_umap_author`, but no 0raw script ever put them in the object, so figure0 always used the Harmony UMAP. Now every 0raw script keeps the author PCA / UMAP when the raw file has them and adds nothing otherwise (logs `Author embeddings kept in obsm: [...]`). Dataset scripts edited: `Kock25.AIDA`, `Yazar22.OneK1K`, `Terekhova23.ABF300` (h5py block reads `obsm`), `Su20` (`sc.read_h5ad`; its raw file has no `obsm`, so nothing changes). Existing `Kock25.AIDA.0raw.h5ad` and `Yazar22.OneK1K.0raw.h5ad` got `obsm['X_umap']` appended in place (aligned by barcode, checked against the raw files; the raw files have no author PCA); their `annot.h5ad` predate this and have no `X_umap_author`, so figure0 stays on the Harmony UMAP until RUN 1 is redone. No `cellPipe.py` change. Docs: CLAUDE.md contract, SKILL.md, new-dataset.md, setup.md, `0raw.template.py`. Not committed yet.
- Skill `workflow-prompts.md`: stage-by-stage prompts and settings for running a dataset start to finish (the user runs every script; Claude edits and reads). Linked from SKILL.md. Not committed yet.
- annot.py figure layout for healthy datasets (no disease / ethnicity panels): `UMAP_COLORS` now ends with `clustR3` and `UMAP_EXTRA_ROW = []`, so figures 1 / 2 are one group of 6 panels (2 rows x 3) instead of rows of 3 / 2 / 1; figure 3 always has 3 columns (`batch` replaces the skipped patient panel when `INTEGRATE_BY = "patient"` with > 30 patients): 2 x 3. Template, Kock25.AIDA and Yazar22.OneK1K; Su20 unchanged (disease panels, own layout). Checked on synthetic data. Not committed yet.
- Rule (user decision): Claude never runs any part of the pipeline; the user runs everything manually and Claude only suggests / offers. Read-only inspection, `py_compile` and synthetic-data tests stay allowed. SKILL.md (new section "Who runs the pipeline"), server-rules.md, CLAUDE.md, setup.md, new-dataset.md updated. Not committed yet.
- `plot_umaps`: the figure title is placed just above the panel titles (`SUPTITLE_FS`, `SUPTITLE_PAD` module constants) instead of at a fixed height; single-row figures (figure3, figure0 author annotation) had the title overlapping the panel titles by ~0.2 in. Checked on synthetic data only (gap 0.53 in for 1 row, 2 rows and 1 panel); no dataset script needs an edit. Bundle copy of cellPipe.py refreshed. Not committed yet.

## 2026-10-28
- annot.py USER INPUT: main settings (`RUN`, `QC_ONLY`, `RES`, `INTEGRATE_BY`, `SUBCLUSTER`, `SUBCLUSTER_RES`, `N_THREADS`) moved to a "Main settings" block at the top, the rest under "Other settings"; values unchanged (checked). Template, Kock25.AIDA and Su20. Other dataset scripts: reorder by hand if wanted. Not committed yet.
- annot.py setting `QC_ONLY` (default `False`): `True` stops RUN 1 after the QC histograms, before cell QC / Harmony / UMAP, so cutoffs can be chosen first. Later RUN 1 steps sit under `else:` (REPL-safe, no `sys.exit`). Added to the template, Kock25.AIDA and, on request, `Su20.annot.py` (backup `Su20.annot.py.bak-before-qconly`; no behaviour change while `False`). Other dataset scripts: add the same lines to use it. Not committed yet.
- **Reverted (user decision): scripts hard-code their dataset name and paths again** (no `__file__` / `SCRIPT_PATH` derivation: it broke pasting into a REPL). Templates carry placeholders `<ds>`, `<dataset_dir>`, `<pipeline_dir>`, `<processed_dir>` that Claude fills from the user's answers (setup.md "How generated scripts are written"; `new-dataset.md`, `SKILL.md` updated). Kept: `sys.path.insert(0, ...)`, `RuntimeError` instead of `sys.exit`, `adata.raw = None` in 0raw. The `SCRIPT_PATH` / derived-path lines below are superseded. Not committed yet.
- Skill `setup.md` + `bundle/` (cellPipe.py, `pbmcMarkers.csv`, `literature_check.py`, umap-reference files, `templates/0raw.template.py` and `annot.template.py`): a teammate can ask Claude to set the pipeline up on a new machine; nothing hard-coded (dataset name and paths derive from the script file location). `new-dataset.md` and `SKILL.md` point to them. `bundle/` is a copy: refresh it after any change to cellPipe.py or the markers. Dataset scripts need no edit. Not committed yet.
- Dataset scripts and templates: `sys.path.append(pipeline)` -> `sys.path.insert(0, pipeline)` so a script always imports its own root's cellPipe even with a `cellpipe.pth` in the env; setup.md step 5b adds that optional `.pth`. Scripts written before this (e.g. Su20) still use `append`: change that one word when a second pipeline copy exists. Not committed yet.
- Dataset scripts and templates: new USER INPUT `SCRIPT_PATH = None` (set to the file's path for REPL / interactive runs, where `__file__` is undefined); a clear exit message replaces the `NameError`. Older scripts (Su20) are unchanged. Not committed yet.
- Dataset scripts and templates: `sys.exit(...)` guards replaced by `raise RuntimeError(...)` (SCRIPT_PATH guard; annot SUBCLUSTER_RES empty / already final): `sys.exit` closes a REPL, and the rest of a pasted script then runs in the shell. Su20 still has the two annot `sys.exit` calls. Not committed yet.
- 0raw script and template: `adata.raw = None` before the save, so counts are stored in `.X` only (a `.raw` copy doubled the file). Not committed yet.

## 2026-10-26
- Skill `annotation.md` (how to decide, rare types): macrophages are rare in PBMC; `MyeMn3_Macro` needs `C1QA` / `C1QB` together with strong `WNT5A`, otherwise a C1Q+ monocyte-like cluster is labelled CD16Mono / CD14Mono. Not committed yet.
- `plot_umaps(centered=(...))`: listed columns (Su20: clustR3) put a bold number at each cluster centre (point nearest the median, white
  outline, no leader lines) and get a 3-column legend; `_repel_labels(inline=True)`. `ORDINAL_CMAP` is now blue (low) to red (high)
  with a yellow middle (was all-red YlOrRd), so WHO subtype / timepoint panels read as a gradient; Healthy / NIL stay grey.
  Su20 `annot.py`: figures 1/2 pass `centered=(clusterKey,)`. `998f773`

## 2026-10-23
- New `marker_sections(path)`: positive marker-file genes by L1 section in file order (lineage genes once; a gene repeats
  only across lineage families, e.g. FCGR3A under NK and monocytes). Su20 final dotplot reads its genes from it instead of a
  hard-coded `DOTPLOT_GENES`; `pbmcMarkers.csv` gets `qc` rows (MKI67, MALAT1, NEAT1, MT-CO2; evidence only, never labels). `c5107c6`
- `pbmcMarkers.csv` and the Su20 dotplot list: NUCB2 removed from dnT again. `a86ad92`
- `pbmcMarkers.csv` and the Su20 dotplot list: NUCB2 added to dnT, C1QB to macrophages, CD68 dropped from the DC types
  (kept for monocytes / macrophages / neutrophils). `30fbfce`
- `pbmcMarkers.csv` and the Su20 dotplot list: ZBTB16, CEBPD removed from MAIT (SLC4A10, TRAV1-2, KLRB1 remain). `d727373`
- `pbmcMarkers.csv`: TRDC, TRGC1 removed from gdT. Su20 final dotplot: `DOTPLOT_GENES` is a dict of L1 sections (same
  order), drawn with a bracket and L1 label per section; TRDC, TRGC1 removed there too. `8af2f9c`
- `pbmcMarkers.csv`: AIM2, IGHD removed from LymBC4_intB. Su20 final dotplot: one flat gene list in the original order
  (`DOTPLOT_GENES` in annot.py User Input, as in the old Terekhova23 / AIDA25 figures) plus MAIT (KLRB1, ZBTB16, CEBPD), gdT
  (TRDC, TRGC1) and ASDC (AXL, SIGLEC6, PPP1R14A, CD22) genes; rows grouped by lineage. `87d9a29`
- `pbmcMarkers.csv`: LymBC4_intB added (CD19, CD79A; TNFRSF13B, AIM2, IGHD). 29 types. `16efdcb`
- `markers/gene-reference/` removed (by the user): `umapReference.py` now holds its own dataset list and label maps. Skill:
  `pct_expected` / `pct_range` rules removed (genes judged by enrichment across clusters); literature check now also
  covers marker genes that behave unexpectedly, and every recommendation to the user cites 1-2 DOIs (never relabel or
  edit the marker file from a paper). `9b86e27`
- `pbmcMarkers.csv` back to the original list (as in `5404a92`: 6 columns, no evidence columns) plus: MAIT KLRB1, ZBTB16, CEBPD;
  gdT TRDC, TRGC1; new MyeDC4_ASDC (AXL, SIGLEC6, PPP1R14A, CD22). 28 types, 124 rows, 67 genes. Edit the CSV directly again:
  `gene-reference/build_pbmcMarkers.py`, `literature_hits.py` and `literature_hits.csv` removed. `bf6c81e`
- `pbmcMarkers.csv`: proliferation markers reduced to MKI67 (STMN1, TYMS, TOP2A removed). `3b6997f`
- `pbmcMarkers.csv`: CD3D and CD3E only in the CD4 T types; CD8 T keep CD8A/CD8B as lineage, dnT / gdT / prolifT have none. `fb56646`
- `pbmcMarkers.csv`: CD3E removed from the CD8 T and other-T types (kept for CD4 T); CD3D stays the T lineage gene. `bea5c63`
- `pbmcMarkers.csv`: original genes back in the original order within each cell type (new genes after them). `52622ac`
- `plot_dotplot(unique=False, cd_names=CD_NAMES)`: each marker section shows all its own genes (e.g. FCGR3A in both NK and
  monocytes) and well-known genes are labelled with their CD / protein name (`FCGR3A (CD16)`, `NCAM1 (CD56)`, ...). Defaults
  unchanged (cluster dotplots identical). Dataset scripts: final dotplot call gets `unique=False, cd_names=cp.CD_NAMES` (Su20 done). `dadbba3`
- `markers/` folders renamed (by the user): `reference/` -> `umap-reference/`, `validation/` -> `gene-reference/`; script and skill
  paths updated. Disease UMAP reference removed (`*.disease.layout.csv`, `pbmcNeighbours_disease.csv`,
  `pbmcUMAPreference_disease.csv/.png`); `umapReference.py` builds the healthy reference only; skill uses it for every cohort
  (weighed less for disease cohorts). `31520dd`
- `pbmcMarkers.csv`: NCR3 dropped from MAIT (SLC4A10, TRAV1-2, KLRB1 remain). `b5b5bf0`
- `pbmcMarkers.csv`: B cells back to the original types and genes (LymBC4_intB removed; MS4A1, IGHD, FCER2, AIM2, XBP1,
  DERL3, CD38 and B negatives dropped); TIGIT, IKZF2 dropped from Treg. New `validation/literature_hits.py` (Europe PMC: papers
  naming the gene with the cell type and "marker") -> `lit_n_papers`, `lit_top_dois` columns. 30 types, 97 genes. `2518315`
- `markers/pbmcMarkers.csv` replaced: v3 genes with the v2 cell types (31 types incl. LymBC4_intB, LymNK5_prolifNK,
  LymTn3_prolifT, MyeDC4_ASDC; no mast/basophil), 110 genes, positives + negatives + quality (`qc`) rows, evidence columns
  pct_expected / pct_range / n_datasets / pct_rival / rival_type / check. Generated by `markers/validation/build_pbmcMarkers.py`
  (rewritten; edit its table, not the CSV). Removed: `pbmcMarkers_v3_draft.csv`, `pbmcMarkers_literature.csv`,
  `validation/pctExpressed_range.py/.csv`; `pctExpressed.py` now measures the marker-file genes. Older versions are in git
  history. Datasets with `MARKERS = "pbmcMarkers.csv"` use it on their next run. `1cacb70`
- Draft `markers/pbmcMarkers_v3_draft.csv` (not the default): the original list re-checked against % expressed in 14 healthy
  PBMC datasets. 28 types, 184 rows (146 pos, 38 neg), 99 genes; undetected / non-specific genes dropped (e.g. PTPN3,
  WNT5A, MPO, CEACAM8, CCR6, FAS, CD68 for DCs, CD27 as a T lineage gene), strong missing ones added, negatives added,
  new Other4_Prolif. Evidence columns: pct_target, pct_rival, rival_type, n_datasets, check, Source, Note.
  Try with `MARKERS = "pbmcMarkers_v3_draft.csv"`. `0214607`

## 2026-10-22
- `plot_umaps`: every UMAP fills its square panel (same ratio in figures 0-3); cell-type labels sit outside the
  panel and the gaps between panels are sized to fit labels and legend. Unlabelled panels (disease, batch, timepoint)
  draw the largest group first and the rarest last, so small groups such as Healthy stay visible. Plots from a light
  object (obs + UMAPs) instead of a full copy. `_repel_labels(fit=False)` for outside labels; default unchanged. `4421d41`
- `_repel_labels`: x and y axis ranges made equal, so labelled UMAPs (figures 0-3, reference plots) keep their true
  shape in the square panel instead of being squeezed sideways by the label columns. `731f011`
- `plot_umaps`: panels can be given as groups (list of lists), each starting a new row; a column that is missing or has
  one value (ignoring NIL/missing) is skipped and logged. `removeLowQual` / `with_removed` keep every obs column of the
  removed cells (`REMOVED_COLS` dropped). Dataset scripts: optional `UMAP_EXTRA_ROW` for figures 1/2 (Su20: clustR3,
  timepoint, ethnicity, with clustR3 labelled). `97eae02`
- `plot_integration` removed (figure `integration_clustR3.png` no longer made). Dataset scripts: delete the
  `cp.plot_integration(...)` line (Su20 done). `9aa7d07`
- `umapHarmony`: HVGs are scaled (z-score, clipped at 10, Seurat ScaleData-style) before PCA, on by default
  (`scale=True`, `scale_max=10`; the scaled matrix is not saved). `hvgBatchKey` removed: HVGs are always picked across
  all cells. `scale=False` reproduces earlier runs exactly. Datasets clustered before this (Su20) get different PCs,
  UMAPs and clusters on their next RUN 1. `726c5e6`
- Marker paths no longer hard-coded: `markers/validation/*.py` and `markers/reference/umapReference.py` find `markers/`
  (and `cellPipe.py`) relative to their own location; the skill names the folder next to `cellPipe.py` instead of a full path. `c0599d9`
- `pbmc-pipeline` skill: "the user" instead of a personal name throughout (SKILL.md, annotation.md, server-rules.md). `82eb82e`
- `markers/pbmcMarkers.csv` reverted to the original list (as in `5404a92`: 27 types, 115 rows, no `pct_expected` columns). The
  v2 panel (32 types) is in git history (`de29598`). Datasets with `MARKERS = "pbmcMarkers.csv"` use it on their next run. `a095ce8`
- `pbmc-pipeline` skill: Python env guangdang -> gongbaiwan (scanpy 1.12.4, was 1.11.5). `15b8896`
- No `layers["lognorm"]` in saved objects: `.X` stays raw counts and HVG/PCA, Wilcoxon markers, agent-table means and
  dotplots normalise on the fly (`_lognorm`: scanpy normalize_total + log1p in chunks of 100,000 cells, identical
  values). `umapHarmony` loses `keep_lognorm` and `layer`; `plot_dotplot` takes `target_sum` instead of `layer`.
  Outputs identical on synthetic data. No dataset-script edit needed; h5ads made before this keep their layer. `b50830c`
- `cellPipe.py` second pass (1,011 -> 896 lines, 48 -> 40 functions), outputs identical on synthetic data:
  `clean_genes(adata, dedup="first")` replaces `remove_unexpressed_genes` + `dedup_genes`; `umapHarmony` absorbs
  `keep_author_embeddings`, `check_batch`, `normalise_log`, `hvg_pca`; one-use helpers folded into their callers
  (`_groups`, `_plot_key`, `_legend_ncol`, `_top10`, `_text_color`, `_ordinal_value`); new `_is_missing` (one
  missing-metadata check) and `_subsample`; no comments or docstrings inside functions; column names, embedding keys,
  layer, label columns, gene patterns and QC cutoffs (`QC_CUTOFFS` replaces `QC_RULES`) are module constants used as
  argument defaults. `with_removed` restored (dropped by accident while stripping docstrings).
  Dataset scripts: `remove_unexpressed_genes(adata)` + `dedup_genes(adata)` -> `clean_genes(adata)` (Su20 done). `40a00da`
- `cellPipe.py` slimmed (1,286 -> 1,163 lines), same outputs on synthetic data: one dotplot `plot_dotplot(..., diagonal=True)`
  replaces `plot_dotplot_diagonal` and `plot_dotplot_final` (final: `diagonal=False`, genes now listed once, in
  groupOrder); `umapHarmony` absorbs `embedHarmony` (new optional `nNeighbors`, `hvgBatchKey`); removed unused
  `plot_embeddings`, `_embedding_panel`, `_add_centroid_labels`, `_centroid_labels`, `_marker_list` and the
  `pltUMAP` / `pltDotplot` arguments of `umapHarmony`, `clustNmarkers`, `subclustNmarkers`; clustNmarkers and
  subclustNmarkers share `_panel`, `_agent_table`, `_rank_markers` (merged agent table gains author_label columns).
  Dataset scripts: `plot_dotplot_diagonal(` -> `plot_dotplot(`; `plot_dotplot_final(adata, path, markers=PANEL)` ->
  `plot_dotplot(adata, path, "annotL2", groupOrder=DOTPLOT_ORDER, markers=PANEL, diagonal=False)` (Su20 done). `9d91923`
- `markers/literature_check.py`: Europe PMC search (PubMed + bioRxiv/medRxiv) for the specific genes of a cluster that fits
  no marker-file type; strong (title/abstract) and weak (full text) hits. Skill: literature check step for unclear
  clusters, hypothesis + DOIs in evidence, never relabel from a paper. `f2ceb0f`

## 2026-10-21
- UMAP plots (`plot_umaps`): annotL2/annotL1 coloured by compartment (`annot_palette`: one hue per L1, distinct shades
  per cell type); labels placed outside the cells with a line to each population centre (`_repel_labels`); ordered
  columns (WHO score, severity, timepoint, or any ordered categorical) get a light -> dark gradient with healthy /
  control / NIL grey (`ordinal_palette`). No change needed in dataset scripts. `de29598`
- `pbmcMarkers.csv`: Other4_MastBaso removed (31 types); CPA3/TPSAB1 back as `qc` mast genes. `de29598`
- `markers/reference/`: rough PBMC layout reference from 12 healthy / 6 disease labelled datasets (`umapReference.py`):
  aligned median UMAP position per cell type, usual nearest neighbours (Harmony PCA), plots. Skill position check now
  compares clusters' neighbours and the overall map with it. `validation/pctExpressed.py` is importable. `de29598`
- `markers/` cleaned: unused `pbmcAnnot.py` removed (not used by the pipeline; Terekhova23 keeps its own copy); the three
  % expressed scripts merged into `markers/validation/pctExpressed.py` (all 14 datasets, healthy donors; `--check` counts
  labelled cells only). Results unchanged, not recomputed. `2f85f47`
- `pbmcMarkers.csv` replaced by the v2 panel (old v1 deleted; it is in git history): 32 types, `pct_expected` /
  `pct_range` / `n_datasets` / `Note` columns. All v1 cell-type names and L1 groups kept; new types LymBC4_intB,
  LymNK5_prolifNK, LymTn3_prolifT, MyeDC4_ASDC, Other4_MastBaso; 207 panel genes (was 84), so dotplots are wider.
  Rebuilt by `markers/validation/build_pbmcMarkers.py`. Datasets with `MARKERS = "pbmcMarkers.csv"` use it on their next run. `2f85f47`
- Draft `markers/pbmcMarkers_v2.csv` (not the default): 32 types (adds LymBC4_intB, LymNK5_prolifNK, LymTn3_prolifT,
  MyeDC4_ASDC, Other4_MastBaso), markers chosen from `pbmcMarkers_literature.csv` + measured detection, with
  `pct_expected` / `pct_range` / `n_datasets` / `Note` columns. Try it with `MARKERS = "pbmcMarkers_v2.csv"`.
  `markers/validation/`: % expressed per cell type in 14 healthy PBMC datasets (`pctExpressed/`, `pctExpressed_range.csv`)
  and the scripts that make them. Skill: judge `_pct` against `pct_expected` when the marker file has it. `131d7c7`
- Skill: missing top markers are a weak point, not a reason to relabel; low-detection subtypes keep their label
  when several of their genes are enriched together (lesson from Su20 Treg). `d94c14b`
- Skill: every cluster is cross-checked against its own top markers (`claude.markers.csv`, pct_in/pct_out);
  high, lowQual and doublet calls must show there, else a weak point. `d1ab7f9`
- Skill: gene-free annotation rules (vocabulary table removed; marker file is the only gene source); rules for reading % of cells expressing (dropout, background); confidence rubric (count weak points). `e2cf2d0`
- CLAUDE.md rewritten as generic rules (AIDA25 handoff, dataset cutoffs and outdated workflow removed); skill: no dataset names or cutoffs in its rules. `b1dd720`
- SKILL.md: "How to annotate" summary (expression with negatives first, then quality, then position check). `e97ccf4`
- CHANGELOG.md added (backfilled from 2026-10-15); skill rule: log every change here. `ea0d19b`
- Merged `claude.geneexp.csv` has `nearest_clusters` again (3 closest by Harmony PCA centroid, every row); skill adds a
  position check after marker-based labelling (lowers confidence, never overrides markers). `1573e57`
- `pbmcMarkers.csv`: 35 negative markers (`Dir = neg`); skill rule: negatives must be low, cited in evidence.
  `MARKERS` setting: each dataset names its marker file (`load_markers(name or path)`). Dataset scripts: add
  `MARKERS = "pbmcMarkers.csv"` and pass `markers=PANEL`. `72d3e38`
- `figure0_authorAnnotation`: author cell types on the author UMAP, else the Harmony UMAP; skipped without author
  labels. Titles and logs name the integration key ("142 patients", not "142 batches"). `a569286`
- Marker panel read from `markers/pbmcMarkers.csv` (grouped by L1); `PBMC_MARKERS` dict removed. CSV gains CTLA4,
  IGHD, KLRB1, TRDC, CSF3R, FCGR3B (markers) and CPA3, TPSAB1, MKI67, TOP2A, MALAT1, NEAT1, MT-CO2 (`Type = qc`).
  Dataset scripts: `DOTPLOT_ORDER` uses L1 names (LymBC, LymT4, ...). `94a6ddf`
- Pseudobulk removed (`pseudobulk`, `pseudobulk_umap`, `who_colors`, `plot_pseudobulk_umap`). RUN 2 keeps removed
  lowQual/doublet cells in `uns["removed_cells"]`; `with_removed()` puts them back in figures 1/2 on reruns. `306b8e3`
- No patient panels in UMAP grids when > 30 patients; integration plot uses batch instead. `ff88fe2`
- Figure 3 grid: 2 columns when patient is not plotted (dataset script change).

## 2026-10-20
- Patient legends max 2 columns; first version of the > 30 patients rule (superseded by `ff88fe2`). `478ece3`
- Subclustering is a separate pass on the saved clustering (`SUBCLUSTER = True` + `SUBCLUSTER_RES`, never
  reclusters); subclusters get markers vs the whole dataset and vs siblings; small subclusters folded. `1584d51`
- Subcluster rows merged into the claude CSVs (no `_sub` files); Harmony and subclustering log a few lines only;
  pandas PerformanceWarning silenced. `7bc4b38`
- Skill: RUN 2 copies the final object to `datasets_processed/`; subcluster-or-not step. `b14eddc`
- `pbmc-pipeline` Claude skill added (linked from `~/.claude/skills`). `93b7cd3`
- `setup_logger(mode="a")` appends logs; diagonal clustering dotplot (`plot_dotplot_diagonal`). `1757420`
- Dataset scripts (Su20): QC moved from 0raw.py to annot.py RUN 1; User Input block at the top; `RUN` switch;
  `INTEGRATE_BY`; `N_THREADS`; claude file names (`claude.geneexp/markers/output.csv`); no clustered h5ad.

## 2026-10-16
- Pseudobulk functions added (removed again 2026-10-21). `90eef6c` .. `df55f37`
- annot RUN 2 does everything: `plot_umaps`, `plot_dotplot_final`, `plot_composition`, `removeLowQual`. `8f4a337`
- `subclustNmarkers` and extra panel markers (MAIT, gdT, Treg, memB, mast, neutrophils). `c57446f`, `593cd16`
- Embedding (part 2) and annotation (part 3) functions, `qc_std`, `plot_integration`. `bf46bd6`, `55eca09`
- Single-run QC with the `QC` dict; `minPctMT`. `4f7a1ee`, `18fd7fb`, `fb6a858`

## 2026-10-15
- Initial shared pipeline (`cellPipe.py`, `CLAUDE.md`, `markers/`), shared-server rules, QC histograms with labelled
  cutoffs, `log_summary`, logging with the cellPipe commit in each log. `5404a92` .. `ebb950d`
