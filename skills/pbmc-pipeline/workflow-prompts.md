# Running a dataset start to finish: prompts for Claude

**You run every script yourself. Claude edits files, reads logs and tables, and tells you what to set next.** Claude never runs
any part of the pipeline (see SKILL.md, "Who runs the pipeline").

**You never need to paste logs or tables:** Claude reads them straight from the dataset folder (`0raw/`, `annot/`,
`annot/figures/`). A prompt is a request, not a status report; send it when you want that step done.

**How to read this page:** each stage has **You** (what you do), a boxed **PROMPT** (copy it and send it to Claude),
**Claude** (what Claude does) and **Done when** (how you know the stage is finished).

Placeholders: `<PY>` = Python of the pipeline environment, `<ROOT>` = datasets root, `<collection>/<ds>` = the dataset folder,
`<ds>` = dataset name. Check free memory (`free -g`) before the big runs on a shared machine.

Run a script as a file, never by pasting it into a Python prompt:

```bash
<PY> <ROOT>/<collection>/<ds>/0raw/<ds>.0raw.py
<PY> <ROOT>/<collection>/<ds>/annot/<ds>.annot.py
```

## The whole run at a glance

```
Setup (once) ──► raw files ──► Stage 0 ──► 0raw.h5ad ──► Stage 1 ──► QC histograms ──► Stage 2 ──► clustered annot.h5ad
                                         (QC_ONLY)    (set cutoffs)    (RUN 1)
   ──► Stage 3 ──► subclusters ──► Stage 4 ──► filled template ──► Stage 5 ──► final annot.h5ad + figures
       (RUN 1, SUBCLUSTER)         (Claude)                         (RUN 2)        └──► Stage 6: relabel (RUN 2 again)
```

---

## Setup: install the pipeline (once per machine or teammate)

Skip this if `<ROOT>/pipeline/` already exists. It installs everything the stages below need: the shared code, the marker files,
the generic rules, the skill link, the processed-files folder and a check of the Python environment.

> ### ▶ PROMPT
> **"Set up the pbmc pipeline in `<ROOT>`."**

The path is optional: without `in <ROOT>` Claude asks for it.

- **Claude:** follows setup.md. It asks once for the datasets root, the Python environment, the processed-files folder, whether
  the machine is shared (and its rules) and whether to use git; then creates `<ROOT>/pipeline/` (`cellPipe.py`, `markers/`,
  `CLAUDE.md`, `CHANGELOG.md`), the folders and the skill link, and verifies the install without touching any data.
- **You:** answer the questions.
- **Done when:** Claude lists the created tree and the checks passed.

---

## Stage 0: get to `0raw.h5ad`

Goal: one cleaned object with raw counts in `.X`, standard sample metadata and a batch column, and no QC yet.
Do 0.1 only if needed.

### 0.1 Raw files are not one h5ad yet (only if needed)

For example 10x folders, csv / tsv matrices, loom, or a Seurat object.

> ### ▶ PROMPT
> **"Convert `<ds>` raw files to one rawData h5ad."**

- **Claude:** writes `0raw/<ds>.make_rawData.py` (names and paths written in); it saves `rawData/<name>.h5ad` and never touches the original files.
- **You:** run that script once.
- **Done when:** `rawData/<name>.h5ad` exists. Then continue with 0.2.

### 0.2 Set up the dataset and write the scripts

> ### ▶ PROMPT
> **"Set up `<ds>` under `<collection>` (raw file: `<file>`)."**

- **Claude:** inspects the raw file read-only, creates `rawData/ 0raw/ annot/ annot/figures/`, writes `<ds>.0raw.py` and
  `<ds>.annot.py` (names and paths written in, `QC_ONLY = True`), and reports what it found: cells, genes, samples,
  where batch comes from, whether counts are in `.X` or `.raw`.
- **Done when:** both scripts exist and compile; you have read the summary.

### 0.3 Run 0raw

- **You:** run `<ds>.0raw.py`.

> ### ▶ PROMPT
> **"Check the `<ds>` 0raw output."**

- **Claude:** checks cells, genes, samples, patients, `Output contract: OK`, counts in `.X` only (no `.raw` copy).
- **Done when:** `0raw/<ds>.0raw.h5ad`, `.sample.csv` and `.patient.csv` exist and the log says `Saved <ds>.0raw.h5ad`.

---

## Stage 1: QC check (stops before Harmony)

- **You:** in `annot.py` set `RUN = 1`, `QC_ONLY = True`, `SUBCLUSTER = False`. Run it.

> ### ▶ PROMPT
> **"Suggest QC cutoffs for `<ds>`."**

- **Claude:** proposes the six cutoffs (`minCount maxCount minGene maxGene minPctMT maxPctMT`) from this dataset's own
  distributions, never another dataset's; sets them if you ask.
- **Done when:** `annot/figures/<ds>.annot.qc_histograms.pdf` exists and you have chosen the cutoffs.

## Stage 2: QC + clustering

- **You:** put the cutoffs in `annot.py`, set `QC_ONLY = False`, `RUN = 1`, `SUBCLUSTER = False`. Run it
  (hours for ~1M cells: run with `nohup` and note the PID).

> ### ▶ PROMPT
> **"Which `<ds>` clusters need subclustering? Give `SUBCLUSTER_RES`."**

- **Claude:** reads `<ds>.claude.geneexp.csv`, `<ds>.claude.markers.csv` and the clustR3 dotplot; lists the clusters that
  clearly hold two cell types of the marker file (minority above ~10%) with evidence, and gives a ready-to-paste
  `SUBCLUSTER_RES` (or says none are needed), with a suggested Leiden resolution per cluster (0.8 default, 0.5 for small or
  mostly-uniform clusters) and the reason for each.
- **Claude, without asking for a go-ahead:** also fills `<ds>.claude.output.csv` directly (annotation is Claude's job, rules in
  annotation.md; nothing is run). Every cluster that is not in `SUBCLUSTER_RES` is annotated now; the clusters to be split are left
  out until the subclustering pass exists (all rows are filled when none need splitting). It also edits `annot.py` directly:
  `SUBCLUSTER = True` and `SUBCLUSTER_RES` (`RUN` stays 1; skipped when none need splitting), checks it compiles and gives the run
  command. You run it.
- **Done when:** `annot/<ds>.annot.h5ad`, the two claude tables, `<ds>.claude.output.csv` (annotated rows for the unsplit clusters) and the clustR3 dotplot exist.

## Stage 3: subclustering (repeat until the splits are clean)

- **You:** check that Claude set `SUBCLUSTER = True` and `SUBCLUSTER_RES` in `annot.py` (to change a resolution, edit it or ask Claude); keep `RUN = 1`. Run it (minutes).

> ### ▶ PROMPT
> **"Are the `<ds>` subclusters clean?"**

- **Claude:** reads the subcluster tables and dotplot (`..._clustR3sub.png`) and judges each split.
- **To change a resolution:** edit that entry, **delete `<ds>.claude.output.csv` first**, then run again. A template that
  already has cell types is kept as is, and its cluster IDs would no longer match the new subclusters.
- **Template after a pass:** `annot.py` keeps a template that already has cell types, so the file stays as annotated in Stage 2 and lacks
  the new subcluster ids. After the pass Claude replaces the rows of the split clusters with the new `clustR3sub` rows and annotates
  them directly (the already-annotated rows are kept). Run RUN 2 only after that.
- **Done when:** the log ends with `Subclustering done` and you are happy with the splits.

## Stage 4: annotation (Claude edits the template, nothing is run)

> ### ▶ PROMPT
> **"Annotate `<ds>`."**

- **Claude:** fills `celltype`, `L1`, `confidence`, `flag`, `evidence` for every row (rules: annotation.md), runs the position
  check against the reference neighbours, and shows the summary.
- **You:** correct any row you disagree with, or ask Claude to.
- **Done when:** no row of `<ds>.claude.output.csv` is blank.

## Stage 5: RUN 2 (final object and figures)

- **You:** set `RUN = 2`. Run it. It removes the lowQual / doublet cells and writes figures 1-3, the final dotplot,
  `<ds>.annot.h5ad` and the copy in `datasets_processed/`.

> ### ▶ PROMPT
> **"Check the `<ds>` final map."**

- **Claude:** checks `figure3_final.png` against `markers/umap-reference/`, the neighbours and the log.
- **Done when:** the log ends with `RUN 2 done` and `datasets_processed/<prefix>_<ds>.annot.h5ad` is updated.

## Stage 6: relabel or refine (as often as needed)

> ### ▶ PROMPTS
> **"Change cluster `<id>` to `<label>`."**
> **"Re-annotate clusters `<ids>`."**
> **"Should cluster `<id>` be subclustered?"**

- **Claude:** edits the template. **You:** run RUN 2 again (relabelling needs no RUN 1). Changing subclusters goes back to Stage 3.

---

## Settings to set in `annot.py` at each stage

| Stage | What you run | `RUN` | `QC_ONLY` | `SUBCLUSTER` | Also |
|---|---|---|---|---|---|
| 0 | `0raw.py` (and `make_rawData.py` if needed) | not in annot.py | not in annot.py | not in annot.py | `DROP_SAMPLES`, `RAW_FILE` in 0raw.py |
| 1 QC check | `annot.py` | `1` | `True` | `False` | cutoffs can stay `None` |
| 2 QC + clustering | `annot.py` | `1` | `False` | `False` | cutoffs set |
| 3 subclustering | `annot.py` | `1` | `False` | `True` | `SUBCLUSTER_RES` filled; delete a filled template if redoing |
| 4 annotation | nothing: Claude edits the csv | | | | |
| 5 RUN 2 | `annot.py` | `2` | `False` | `True` or `False` (ignored) | template fully filled |
| 6 relabel | `annot.py` | `2` | `False` | ignored | edit the csv, run again |

## Optional prompts

> ### ▶ PROMPTS
> **"Compare the author's Bad quality cells with my labels."**
> **"Check the figure layout."**
