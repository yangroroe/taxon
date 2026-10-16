# Handoff: build AIDA25.0raw.py (PBMC pipeline refactor, raw step)

Context from a planning session with Claude (claude.ai, 2026-10-15). Everything below has been reviewed and agreed with the maintainer. **Keep the existing pipeline's behaviour intact; change only what this file says.**

## monster2 is a shared server

Teammates and the maintainer's boss run their own jobs here (some are other Claude sessions).

- **Never kill, signal, renice or modify a process you did not start.** Only touch processes owned by `yylim`, and only ones you started.
- Stop a job by its exact PID (`kill <PID>`), recorded when you start it. Never use `pkill -f` / `killall` with a name pattern: it can match other users' jobs.
- Any `pgrep`/`ps` lookup gets `-u yylim`. Wait for a job with `while kill -0 <PID>; do sleep 30; done`, not `while pgrep -f <pattern>` (that matches its own command line and other users').
- Never read, edit, move or delete files outside `/home/ouyangjfc/home/yylim/`.
- Run long jobs in the background with `nohup`, and check `free -g` before starting a large one; memory is shared.

## Goal

Split the current single PBMC preprocessing script into two scripts per dataset:

| Script | Output | Content |
|---|---|---|
| `<dataset>.0raw.py` | `<dataset>.0raw.h5ad` | **All dataset-specific decisions**: collation, counts, metadata, gene handling, QC, CSVs |
| `<dataset>.annot.py` | `<dataset>.annot.h5ad` | Fully standard code (Harmony, clustering, annotation, figures) — **not part of this task** |

This task: build `AIDA25.0raw.py` for **one dataset (AIDA25)**, using shared functions in `cellPipe.py`.

## Files

- `<original AIDA25 script>` — current working pipeline. Reference for behaviour, dataset-specific code (Step 1 metadata, gene filters) and expected outputs.
- `cellPipe.py` — draft shared functions written in the planning session. **Untested.** Review, fix bugs, keep the function names and signatures unless there is a real reason to change them.

## cellPipe.py functions (raw step)

| Function | Purpose |
|---|---|
| `setup_logger(log_path, name)` | File + stdout logging. The log file is overwritten each run; its first line is the name and the cellPipe git commit. Only key details are logged: cell/gene counts, raw-count source, anything removed, cutoffs, files saved |
| `log_summary(adata, label)` | Logs cells, genes, patients, samples |
| `ensure_raw_counts(adata)` | Find raw counts in `.X`, `.layers`, `.raw.X` (in that order) → put in `.X`. **Raises** if none found. Logs the source slot. |
| `computeQC(adata, symbol_col, mt_prefix, obs_keep)` | MT/RB/HB flags + `nGene, nCount, pctMT, pctRB, pctHB`; keeps only standard obs columns; sets `celltype.author` to `"NIL"` if absent |
| `plot_qc_histograms(adata, pdf_path, thresholds)` | QC histogram PDF: one linear page per metric (pctMT, pctRB, pctHB, nGene, nCount) + log-scale nCount and nGene pages; cutoff lines labelled with value and cells removed; pages without a cutoff say "No cutoff applied" (or "Explore mode") |
| `remove_unexpressed_genes(adata)` | Drop zero-count genes |
| `dedup_genes(adata, keep="first")` | Drop duplicated gene symbols, logs which |
| `drop_incomplete_samples(adata, cols)` | Drop whole samples with missing metadata |
| `applyQC(adata, minCount, maxCount, minGene, maxGene, minPctMT, maxPctMT, keep_barcodes)` | Inclusive cutoffs, applied one at a time; logs each cutoff and cells remaining |
| `check_raw_output(adata)` | Enforces the output contract (below); raises on violation |
| `write_meta_csvs(adata, prefix)` | `<prefix>.sample.csv` + `<prefix>.patient.csv` from final cells |
| `umapHarmony(adata, batchKey, nPCs, pltUMAP)` | annot step 5: normalise + log1p (layers['lognorm'], X stays raw) → 2,000 HVG → PCA → unintegrated UMAP and Harmony UMAP on `batch` |
| `clustNmarkers(adata, res, pltUMAP, pltDotplot, csvMarkers, csvAgent)` | annot step 6: Leiden (`clustR{res}`) on the Harmony graph, top markers per cluster, agent table for the Claude annotation |
| `subclustNmarkers(adata, clusterKey, subclusters, key_added, pltDotplot, csvMarkers, csvAgent)` | annot step 6b: re-cluster chosen parents (`{cluster: resolution}`) on their own Harmony PCs; labels `<parent>.<n>` in `clustR3sub`; markers vs sibling subclusters, agent table, dotplot. Used to split mixed clusters (MAIT, memB, Treg, gdT, cDC1, ILC) |
| `write_claude_template(adata, path, clusterKey)` | empty `claude.csv`, one row per cluster: cluster, celltype, L1, confidence, flag, evidence |
| `annotateClust(adata, oupCLAUDE, clusterKey)` | annot run 2: adds annotL2, annotL1, annotConf, annotFlag and `qc_std` (False = lowQual/doublet); keeps all cells |
| `removeLowQual(adata)` | annot run 2: keeps the qc_std True cells and drops the `qc_std` column (final object) |
| `plot_umaps(adata, panels, path, title, labelled)` | Large square UMAP grid, panels = (basis, obs column, title); centroid labels on annotL2/annotL1. Figures 1–3 |
| `plot_dotplot_final(adata, path)` | PBMC marker panel by annotL2 |
| `plot_composition(adata, path, groupBy, groupOrder)` | Mean per-sample cell type proportions per group |

## annot.py: two runs, one script

- Run 1 (no `claude.csv`): cluster + subcluster → `<dataset>.annot.clustered.h5ad`, agent/markers tables, integration + dotplots, empty `claude.csv`; stops. Log `<dataset>.annot.run1.log.txt`.
- Claude fills `claude.csv` from the agent/markers tables and dotplots.
- Run 2: annotate → figure1_unintegrated + figure2_integrated (all cells incl. lowQual/doublet) → `removeLowQual` → **`<dataset>.annot.h5ad` (final, QC-ed cells, no qc_std)** → figure3_final (unintegrated + integrated, final cells), dotplot_final, plot.composition. Log `<dataset>.annot.run2.log.txt`.
- The all-cells annotated object is not saved. No separate plot script.

## pseudobulk.py: one script, after annot

`pbmc/<dataset>/pseudobulk/<dataset>.pseudobulk.py` reads the final `<dataset>.annot.h5ad`:
- `pseudobulk(adata, groupKey="patient", minCells)`: sums raw counts over all cells of each patient -> `<dataset>.pseudobulk.h5ad` (X = summed counts, layers logcpm, obs = patient metadata + nCells; metadata that varies within a patient keeps the first sample's value, logged; timepoint lists all, e.g. T1+T2)
- `pseudobulk_umap(pb)`: CPM + log1p, top 2,000 variable genes, scale, PCA, neighbours, UMAP
- `plot_pseudobulk_umap` -> `pseudobulk/figures/<dataset>.pseudobulk.umap.png` (numeric columns such as age on a colour scale; `palettes={"subtype": who_colors()}` puts WHO scores on a Spectral gradient, Healthy grey)

## Output contract for `<dataset>.0raw.h5ad`

`annot.py` will rely on this without re-checking:

- `X` holds raw counts (non-negative, integer-valued; float dtype allowed). **X stays raw** — normalisation happens later in a copy/layer.
- `var_names` are unique gene symbols.
- `obs_names` (barcodes) are unique.
- `obs` has the 10 standard columns (`sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`) + `celltype.author` + `nGene, nCount, pctMT, pctRB, pctHB`, with **no missing values**.
- Only cells passing the basic QC cutoffs. Low-quality cells found after annotation are flagged in `annot.py` with `qc_std` (False = lowQual/doublet).

Missing = NaN, `"nan"`, empty, `"none"`, `"null"`. The placeholders `"NIL"`, `"na"` (unknown age) and `"U"` (unknown sex) are valid.

`batch` is the column Harmony will use. It must be the sequencing batch (or another batch explicitly chosen in Step 1). For AIDA25 it is `scRNA-seq Experimental Batch` from `mmc1.xlsx`.

## QC cutoffs (single run)

The user types the QC cutoffs into the `QC` dict under "User Input" before running (`None` = bound not applied). One run draws the QC histograms with the cutoffs as labelled red dashed lines, applies the cutoffs with `applyQC(**QC)`, and writes the CSVs and `0raw.h5ad`. To change cutoffs, edit `QC` and rerun.

No interactive `input()` prompts: they break on HPC batch jobs and leave no record. Cutoffs live in the config and the log.

## Folder layout and output location

The shared pipeline code lives in one folder at the **datasets root**, `datasets/pipeline/`, outside any collection, because it will serve both PBMC datasets and scPert datasets. Every dataset script imports it from there. `scPert/` and `ImmuneAtlas/` datasets are not processed in this task. Each dataset folder keeps its existing files untouched.

**All 0raw outputs go to one configurable folder, `OUT_DIR`.** For now it is a temporary folder, `<dataset_dir>/0raw/`; the final location will be `rawData/`, so moving it later is a one-line config change. The histogram PDF goes to the dataset's existing `figures/`.

```
/home/ouyangjfc/home/yylim/datasets/        ← open Claude Code here
├── pipeline/                         shared code (git repo), used by pbmc/ and scPert/
│   ├── cellPipe.py                   shared functions
│   ├── CLAUDE.md                     this handoff file, renamed (instructions for Claude Code)
│   └── markers/                      pbmcAnnot.py, pbmcMarkers.csv
├── pbmc/
│   ├── Su20/
│   │   ├── rawData/                  input files (later also Su20.0raw.h5ad)
│   │   ├── figures/                  existing; the 0raw step adds Su20.0raw.qc_histograms.pdf
│   │   ├── 0raw/                     ← OUT_DIR (temporary): everything else the 0raw step writes
│   │   │   ├── Su20.0raw.py          dataset script (config + dataset-specific code only)
│   │   │   ├── Su20.0raw.pipeline_log.txt
│   │   │   ├── Su20.0raw.h5ad                               
│   │   │   ├── Su20.0raw.sample.csv                         
│   │   │   └── Su20.0raw.patient.csv                        
│   │   └── existing files (Su20.raw.*, archive/, markers/, other figures …) — do not modify, move or overwrite
│   ├── AIDA25/                       same layout
│   └── …                             other PBMC datasets, same layout
├── scPert/                           will use pipeline/ later; not part of this task
└── ImmuneAtlas/                      not part of this task
```

### Dataset script template

Each `<dataset>.0raw.py` holds only its config and dataset-specific code, and calls the pipeline module for everything else. Adding a dataset = copy the script, rewrite the config and the dataset-specific blocks.

Use `pbmc/Su20/0raw/Su20.0raw.py` as the template: Config, User Input (`QC` dict, `DROP_SAMPLES`), then 1) Load data, 2) sample metadata, 3) cell metadata and batch (dataset-specific), 4) QC metrics, gene QC, histograms (`thresholds=QC`), `applyQC(adata, **QC)`, 5) save.

The `markers/` folder inside each existing dataset folder stays as it is (old runs used it); new code imports `pbmcAnnot` from `pipeline/markers/`.

The standard metadata columns (`META_STD`) are PBMC/patient-oriented. Keep them as the default but let functions take the column list as an argument (most already do via `cols` / `obs_keep`), so scPert can pass its own set later without changing the module.

### Versioning

Because one module serves every dataset, a change to it affects all future runs. `datasets/pipeline/` is a git repository (code only; it holds no data). `setup_logger` writes the current git commit of the module into each pipeline log, so every output records which pipeline version made it.

- Paths in the config: `dataset_dir` (inputs read from `dataset_dir + "rawData/"`), `OUT_DIR = dataset_dir + "0raw/"` and `FIG_DIR = dataset_dir + "figures/"`. Create both if missing. The histogram PDF goes to `FIG_DIR`; every other output path is built from `OUT_DIR`; nothing is written anywhere else.
- CSVs are named `<dataset>.0raw.sample.csv` / `<dataset>.0raw.patient.csv` so they never collide with the existing `<dataset>.raw.*.csv` (call `write_meta_csvs(adata, OUT_DIR + datasetName + ".0raw")`).
- The existing `<dataset>.raw.*` files are the validation reference; they stay where they are until the maintainer has checked the new outputs.

## AIDA25.0raw.py — steps

Config block at the top: `datasetName`, paths, and

```python
QC = {"minCount": 1500, "maxCount": None, "minGene": None, "maxGene": None, "minPctMT": None, "maxPctMT": 10}   # original AIDA25 cutoffs
```

For validating against the existing AIDA25 run, the original cutoffs are `{"maxPctMT": 10, "minCount": 1500}`.

1. **Load** `rawData/AIDA_freeze2.h5ad` and `rawData/mmc1.xlsx` (header=1). Drop European pooled controls (as in the original).
2. **Step 1 metadata** — build obs exactly as the original's `patientMetaFull` (10 standard columns + `celltype.author` from `Annotation_Level3`, index = barcodes).
3. **`ensure_raw_counts`**.
4. **`computeQC(adata, symbol_col="feature_name")`** — on the **full gene set, before gene filtering**, so nCount/pctMT match the original exactly.
5. **`plot_qc_histograms(adata, FIG_DIR + datasetName + ".0raw.qc_histograms.pdf", thresholds=QC)`** on all loaded cells, cutoffs drawn as lines.
6. **Gene handling** (dataset-specific, CELLxGENE schema):
   - keep `feature_is_filtered == False`
   - `remove_unexpressed_genes`
   - set index to `feature_name`, rename column to `gene_symbol`
   - `dedup_genes(keep="first")` (AIDA25 has 6 duplicated symbols)
7. **`drop_incomplete_samples`** (expected: none dropped for AIDA25).
8. **`applyQC(adata, **QC)`**.
9. **`check_raw_output`**.
10. **`write_meta_csvs(adata, OUT_DIR + datasetName + ".0raw")`** → `AIDA25.0raw.sample.csv`, `AIDA25.0raw.patient.csv`.
11. Save `OUT_DIR + "AIDA25.0raw.h5ad"`.

Log file: `OUT_DIR + "AIDA25.0raw.pipeline_log.txt"`. Histograms: `FIG_DIR + "AIDA25.0raw.qc_histograms.pdf"`. The script itself lives at `AIDA25/0raw/AIDA25.0raw.py` and imports `cellPipe` from `datasets/pipeline/`.

## Validation

1. Test `cellPipe.py` on small synthetic AnnData (counts in X / in a layer / in `.raw` / none → must raise; duplicated genes; a sample with missing metadata; explore mode writes only the histogram PDF and log, no h5ad; apply mode with `{"maxPctMT": 10, "minCount": 1500}`).
2. **Do not run on the real dataset until the maintainer confirms.**
3. Then compare with the existing AIDA25 run (QC-passed cells). Expected:
   - 1,178,372 cells after dropping European controls
   - 33,210 genes after gene handling
   - 1,161,716 cells after QC
   - same obs values for those cells

## Out of scope for this task

- `annot.py` (Harmony, clustering, annotation, figures 1–3, low-quality removal) — done, see above
- Claude-based cell type annotation skill
- Other datasets (Su20 etc.) — they will reuse `cellPipe.py` with their own Step 1 and gene handling
