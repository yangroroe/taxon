---
name: pbmc-pipeline
description: Run, set up or annotate a PBMC single-cell dataset with the user's cellPipe pipeline on monster2 (<dataset>.0raw.py -> <dataset>.annot.py RUN 1 -> fill <dataset>.claude.output.csv -> RUN 2). Use when asked to run 0raw/annot for any dataset, set up this pipeline (new machine or teammate), add a new PBMC dataset, change QC cutoffs / integration / clustering, annotate clusters or fill in claude.output.csv, or check on a running pipeline job.
---

# PBMC pipeline (cellPipe)

Shared code: `/home/ouyangjfc/home/yylim/datasets/pipeline/cellPipe.py` (git repo; every log records its commit).
Datasets: `/home/ouyangjfc/home/yylim/datasets/pbmc/<dataset>/` with `rawData/`, `0raw/`, `annot/`, `annot/figures/`.
Python env: **gongbaiwan** (`~/miniconda3/envs/gongbaiwan/bin/python`; has harmonypy, igraph, scanpy).

monster2 is shared with teammates and the user's boss. Read [server-rules.md](server-rules.md) before starting, watching or stopping any job.

## Who runs the pipeline: the user, never Claude

Never run any part of the pipeline: not `<ds>.0raw.py`, not `<ds>.annot.py` (any RUN, SUBCLUSTER or QC_ONLY setting), not a
`cellPipe` function or a figure re-render on real data. Assume the user runs every step manually. After editing a script or its
settings, say what changed and give the exact command; only suggest running it for them, and run it only if they then say yes
(that approval covers that one run). Allowed without asking: read logs, CSV tables and the obs / var of h5ad files (read-only),
syntax checks (`py_compile`), and tests of a `cellPipe.py` change on small synthetic AnnData.

## The two scripts

| Script | Does | Main output |
|---|---|---|
| `0raw/<ds>.0raw.py` | load raw counts, sample + cell metadata, batch, drop `DROP_SAMPLES` and incomplete samples, keep the author PCA / UMAP in `obsm` if the raw file has them. **No QC.** | `<ds>.0raw.h5ad`, `<ds>.0raw.sample.csv`, `.patient.csv` |
| `annot/<ds>.annot.py` | `RUN = 1`: gene QC + cell QC -> Harmony -> Leiden (`SUBCLUSTER = False`), or subcluster chosen clusters of the saved object (`SUBCLUSTER = True`). `RUN = 2`: annotate -> remove lowQual/doublet -> final figures | `<ds>.annot.h5ad` (overwritten by RUN 2), `<ds>.annot.sample.csv`, `.patient.csv`, copy `datasets_processed/pbmc_<ds>.annot.h5ad` |

Every setting lives in the boxed **USER INPUT** block at the top of each script. Edit only there.
annot USER INPUT: `RUN`, `N_THREADS`, QC cutoffs (`minCount maxCount minGene maxGene minPctMT maxPctMT`, `None` = off), `QC_ONLY` (`True` = stop after the QC histograms), `INTEGRATE_BY` (`"patient"` or `"batch"`), `RES`, `SUBCLUSTER` (`False` = QC + clustering; `True` = only subcluster, never recluster), `SUBCLUSTER_RES` (`{"6": 0.8, ...}`), `MARKERS` (marker file: panel genes + annotation vocabulary, default `pbmcMarkers.csv`), `DOTPLOT_ORDER` (L1 groups of `MARKERS`), figure settings.

## Running a dataset

The whole script runs each time; `RUN` picks the block. Never run parts of it unless the user is working interactively.

1. **0raw**: `python <ds>.0raw.py` in `0raw/`. Wait for `Saved <ds>.0raw.h5ad` in `0raw/<ds>.0raw.pipeline_log.txt`.
2. **annot RUN 1**: set `RUN = 1`, `SUBCLUSTER = False`, run `<ds>.annot.py` in `annot/`. Starts from `0raw.h5ad`. Writes:
   - `<ds>.annot.h5ad` (clustered), `<ds>.claude.geneexp.csv`, `<ds>.claude.markers.csv` (one entry per clustR3 cluster)
   - `figures/<ds>.annot.qc_histograms.pdf`, `.dotplot_clustR3.png` (diagonal order)
   - an empty `<ds>.claude.output.csv` (rewritten while empty; kept once cell types are filled in)
3. **Check QC**: open `qc_histograms.pdf`. If cutoffs need changing, edit them and redo RUN 1.
   For a new dataset do this first: `QC_ONLY = True` runs only load + QC metrics + the histograms and stops before cell QC, Harmony and UMAP
   (minutes, not hours); choose the cutoffs, set `QC_ONLY = False`, run RUN 1.
4. **Subcluster (optional) + annotate**: Claude names mixed clusters; Claude sets `SUBCLUSTER = True` +
   `SUBCLUSTER_RES` in annot.py and the user runs RUN 1 again (subclustering only, minutes; repeatable). Then fill in
   `<ds>.claude.output.csv`, see [annotation.md](annotation.md).
5. **annot RUN 2**: set `RUN = 2`, run again. Loads `annot.h5ad`, annotates, writes figure1/figure2 (all cells), removes lowQual/doublet, overwrites `<ds>.annot.h5ad`, writes `<ds>.annot.sample.csv` / `.patient.csv`, figure3, `dotplot_final`.
   **RUN 2 always copies the final object to `/home/ouyangjfc/home/yylim/datasets_processed/pbmc_<ds>.annot.h5ad`**
   (overwrites the previous copy; check the log line `Copied final ...`). Every annot.py must keep this step:
   if a dataset's script lacks it, add it before RUN 2 (see new-dataset.md).
   Figures 1/2 always include the lowQual/doublet cells: RUN 2 keeps the removed cells' labels and UMAP positions in
   `uns['removed_cells']` of the final object, and a later RUN 2 plots them again (`cp.with_removed`).
   Relabelling only needs RUN 2 again, not RUN 1.

Background command (the user runs it; start it for them only if they say yes to your suggestion; check `free -g` first):

```bash
cd ~/datasets/pbmc/<ds>/annot && nohup ~/miniconda3/envs/gongbaiwan/bin/python <ds>.annot.py > <ds>.annot.nohup.out 2>&1 &
echo $!          # record this PID
```

Progress: `tail -f <ds>.annot.pipeline_log.txt` (appended each run; each run starts with `===== RUN n =====`). Errors: `tail -50 <ds>.annot.nohup.out`.
RUN 1 on ~530k cells takes most of its time in Harmony (PyTorch on CPU, faster with more `N_THREADS`) and the two UMAPs (single-threaded).

## How to annotate (summary; full rules in [annotation.md](annotation.md), read it before annotating)

Genes and labels come only from the dataset's `MARKERS` file (+ `lowQual`, `doublet`); no genes are listed here.
Decide each cluster in this order, using `<gene>_pct` (% of cells expressing) compared across clusters:

1. **Gene expression decides.** Lineage positives in most cells, subtype positives enriched vs other clusters (dropout
   keeps some true markers at 10-30%), and the label's negatives (`Dir = neg`) low, roughly < 15%.
2. **Cross-check every cluster with its own top markers** (`claude.markers.csv`, `pct_in` / `pct_out`): high,
   lowQual and doublet calls must be visible there (rules in annotation.md), else a weak point.
3. **Quality.** lowQual: low nGene/nCount, high pctMT, MT-/ribosomal or `qc` genes on top, no clear lineage.
   doublet: two lineages high together. Patient-driven (`top_patient_frac` > ~0.5): label, medium at most.
4. **Position check, last.** `nearest_clusters` (Harmony PCA) should share the L1 lineage and match the usual neighbours in
   `markers/umap-reference/pbmcNeighbours_healthy.csv` (overall map vs `pbmcUMAPreference_healthy.png`); a mismatch lowers
   confidence and never overrides clear marker evidence.
   Clusters that fit no type, or marker genes that behave unexpectedly: keep the closest label at low confidence and
   report the genes to the user (annotation.md); never relabel or edit the marker file yourself.
5. **Confidence** = count of weak points (rubric in annotation.md): 0 high, 1 medium, 2+ low. **Evidence** cites
   positives and one negative as % of cells. Show the user a summary before RUN 2.

## Other tasks

- **Prompts for a whole run** (what to run, what to ask Claude at each stage): [workflow-prompts.md](workflow-prompts.md).
- **Set up the pipeline** (new machine / teammate / first dataset): [setup.md](setup.md); it installs everything from `bundle/`, markers included.
- **New dataset**: [new-dataset.md](new-dataset.md). Scripts are generated with the dataset name and paths filled in (setup.md).
- **Figures 0-3, UMAP style (colours, dots, label lines), recreating them for a new dataset**: [figures.md](figures.md).
- **Integration key**: `INTEGRATE_BY = "patient"` removes donor effects but patient is confounded with disease severity in disease cohorts; `"batch"` (sequencing chip) keeps biology. Compare the `batch`, `patient`, `disease`, `subtype` panels of figure 2 before choosing.
- **Changing `cellPipe.py`**: it serves every dataset. Keep existing defaults and signatures, add options instead; test on small synthetic AnnData, never the real data; ask before committing.
- **Log every change** to `cellPipe.py`, `markers/` or this skill in `/home/ouyangjfc/home/yylim/datasets/pipeline/CHANGELOG.md`:
  a line under today's date (newest first) saying what changed, any edit dataset scripts need, and the commit hash.
  Read CHANGELOG.md only when asked what changed or when a dataset script seems out of date.
