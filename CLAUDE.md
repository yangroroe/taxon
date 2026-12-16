# datasets/pipeline: shared single-cell preprocessing code

Generic rules for every dataset. Dataset-specific choices (file names, metadata parsing, QC cutoffs, samples to
drop, subclusters) live only in that dataset's scripts, never here or in the skill.
How to run, annotate or set up a dataset: the nine stage skills of the `taxon` plugin (`plugins/taxon/skills/`), with their common pages in `plugins/taxon/shared/`.

## monster2 is a shared server

Full server rules: the global `~/.claude/CLAUDE.md` on monster2, and `plugins/taxon/shared/server-rules.md`.
Repeated here, because they matter most and another user's session may load neither:

- **Never kill, signal, renice or modify a process you did not start.** Stop a job by its exact PID, never `pkill -f` / `killall`. Any `ps` / `pgrep` lookup gets `-u $(whoami)`.
- Never run any part of the pipeline (a script, or a `cellPipe` function or figure re-render on real data): the user runs it manually. Suggest the command and offer; run it only if the user then says yes.

## Layout

```
datasets/
├── <clone>/               this git repo: cellPipe.py, markers/, templates/, plugins/taxon/, env/, CHANGELOG.md (code only, no data)
├── <collection>/<ds>/     e.g. Healthy-core/<ds>/
│   ├── rawData/           inputs
│   ├── 0raw/              <ds>.0raw.py and its outputs
│   └── annot/             <ds>.annot.py, its outputs, figures/
└── ...
```

Existing files in a dataset folder (older runs, author files) are never modified, moved or overwritten.

## Two scripts per dataset

| Script | Holds | Output |
|---|---|---|
| `<ds>.0raw.py` | everything dataset-specific: loading, sample/cell metadata, batch, gene handling, samples to drop. No QC. | `<ds>.0raw.h5ad` + sample/patient CSVs |
| `<ds>.annot.py` | standard code: QC, Harmony, clustering, subclustering, annotation, figures; only its User Input block changes per dataset | `<ds>.annot.h5ad` |

Shared logic goes in `cellPipe.py`; scripts hold only configuration and dataset-specific code.
annot.py calls, in order: `ensure_raw_counts`, `computeQC`, `clean_genes`, `plot_qc_histograms`, `applyQC`,
`umapHarmony`, `clustNmarkers`, `plot_dotplot`, `plot_author_annotation`, `subclustNmarkers`,
`write_claude_template`, `annotateClust`, `with_removed`, `plot_umaps`, `removeLowQual`, `plot_dotplot(diagonal=False)`.
One function per job: extend an existing function with an option rather than adding a near-copy, and fold a
helper of a few lines into its caller instead of giving it its own function.

## Code style in `cellPipe.py`

- No comments or docstrings inside functions; the function list above and `CHANGELOG.md` say what each one does.
- Nothing hard-coded inside a function: column names (`SAMPLE`, `PATIENT`, `BATCH`, `AUTHOR`), embedding keys (`PCA`,
  `UMAP`, `PCA_H`, `UMAP_H`), the normalisation total (`TARGET_SUM`), label columns (`L2`, `L1`, `QC_STD`), gene patterns and QC
  cutoffs are module constants, used as argument defaults so another collection can pass its own.

## Conventions

- Every setting sits in the boxed **USER INPUT** block at the top of a script. No interactive `input()` prompts
  (they break batch jobs and leave no record): settings live in the script and are written to the log.
- Logs are appended per run (`<ds>.<step>.pipeline_log.txt`); each run's first line names the cellPipe git commit.
  Log key facts only (counts, cutoffs, files saved), never parameter dumps or per-iteration progress.
- UMAP figures 1 / 2 (annot.py RUN 2) are 2 rows x 3 columns: `UMAP_COLORS = [annotL2, clustR3, patient, batch, sex, ethnicity]` (row 1: annotL2 to spot bad cells, clustR3, patient;
  row 2: batch, sex, ethnicity), `UMAP_EXTRA_ROW = []`; single-valued or missing columns are skipped. Figure 3 is 2x2: `FIG3_COLORS = [annotL1, annotL2]` (row 1 unintegrated, row 2 integrated).
  Titles: the patient panel reads `patient (N patients)`; only integrated panels name the integration (`integrated (Harmony on <INTEGRATE_BY>)`); figure 1 and the unintegrated row are just `unintegrated`; no batch count in titles.
  `plot_umaps` rules: points of patient / batch / sex / ethnicity are shuffled (`SHUFFLE_COLS`) so no group hides the others; sex is pink (F) / navy (M) (`SEX_COLORS`);
  a column with more than `LEGEND_MAX` (60) categories (patient, clustR3) gets colours but no legend; other legends are split into as many columns as needed
  (up to `LEGEND_MAX_COLS` = 4) to fit the panel height. Legends of `COUNT_COLS` (batch, sex, ethnicity) read `F (nPatient = 97)`: patients per category, from the `patient` column.
- Cell QC cutoffs in annot.py are inclusive at both ends (`_qc_pass`: `>=` for `min*`, `<=` for `max*`), and their comments say so: `# keep cells with nCount >= minCount (min UMI per cell, inclusive)`.
  Any new or copied annot.py keeps these comments (the template has them).
- Marker panel and annotation vocabulary come from the dataset's `MARKERS` file in `markers/`
  (`pbmcMarkers.csv` for PBMC; other tissues need their own file with the same columns, incl. `Dir = neg` rows).
- Standard metadata columns (`META_STD`) are the default; functions take the column list as an argument, so other
  collections can pass their own.

## `<ds>.0raw.h5ad` contract (checked by `check_raw_output`; annot.py relies on it)

- `X` holds raw counts (non-negative, integer-valued; float dtype allowed). X stays raw in every saved object (no lognorm layer): functions that need
  log-normalised values (HVG/PCA, markers, agent tables, dotplots) normalise a copy on the fly (`_lognorm`).
- `var_names` are unique gene symbols; `obs_names` (barcodes) are unique.
- `obs` has the standard columns (`sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`)
  with no missing values. Missing = NaN, `"nan"`, empty, `"none"`, `"null"`; the placeholders `"NIL"`, `"na"`
  (unknown age) and `"U"` (unknown sex) are valid. Author cell types go in `celltype.author` (else `"NIL"`).
- `batch` is the sequencing batch (pool / chip / lane / run) unless the dataset script documents another choice. It comes from the metadata files, not a guess
  (see "Metadata sources" below); no batch information anywhere = `"NIL"`.
- Author embeddings: if the raw file has an author PCA / UMAP, 0raw keeps them as `obsm['X_pca']` / `obsm['X_umap']` (only those present; a file
  without them gets none). `umapHarmony` renames them to `X_pca_author` / `X_umap_author`; figure0 (author annotation) is drawn on
  `X_umap_author`, else on the Harmony UMAP.
- All cells after dropping samples; QC happens in annot.py.

## Metadata sources for `<ds>.0raw.py`

Sample / cell metadata (batch, timepoint, subtype, ...) comes from the files, never from a guess:

1. Look first at what is in `<ds>/rawData/`: metadata CSVs (batch tables are named `*_batch.csv` / `*_batchOBS.csv`, one per dataset; other
   clinical tables such as CLUES SLEDAI stay in their own CSV) and the `obs` of the rawData h5ad. Then the same dataset's old folder
   (`datasets_old/pbmc/<old name>/rawData/`) for a metadata CSV or an h5ad `obs` with batch information.
2. Only then parse the barcode, and only when it is a good assumption: the parsed value has a plausible number of batches and matches the paper or
   supplement (Terekhova23 `ALAW-AS<pool>`, Kock25 `<site>_<Bnnn>`). A barcode suffix that gives far too many batches for the cell count
   (Perez22: 84 suffixes = 10x libraries, not the 4 processing batches) is not a good assumption.
3. State the batch choice to the user at set-up: which column / pattern, where it comes from, how many values. If no batch is found, tell the user to check.
   If there is really no batch information, set `batch = "NIL"`.
4. The same for `timepoint`, `subtype` and every other field: use the file's information, else `"NIL"`. Never assume a value the files do not give.

## Changing the pipeline

`cellPipe.py` serves every dataset, so a change affects all future runs.

- Keep existing defaults and function signatures; add options instead.
- Test on small synthetic AnnData, never on real data.
- **Bump `version` in `plugins/taxon/.claude-plugin/plugin.json` whenever anything under
  `plugins/taxon/` changes.** Installed copies are keyed by that version: `claude plugin update` compares
  version strings, so without a bump nobody - the user included - ever receives the change, and
  `git pull` does not help, because the skill is served from
  `~/.claude/plugins/cache/yylim/taxon/<version>/`, not from the clone.
- Ask the user before committing. Add a dated line to `CHANGELOG.md` for every change (what changed, any edit dataset
  scripts need, the commit hash).
