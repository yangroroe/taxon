"""
<ds>.annot.py — QC, clustering, annotation and figures of one dataset -> annot/<ds>.annot.h5ad

RUN = 1, SUBCLUSTER = False  QC + clustering from <ds>.0raw.h5ad -> <ds>.annot.h5ad + claude tables + empty template
RUN = 1, SUBCLUSTER = True   subcluster the SUBCLUSTER_RES clusters of the saved <ds>.annot.h5ad (no QC, no
                             reclustering) -> claude tables + template at clustR3sub level (rerun freely)
RUN = 2                      annotate with <ds>.claude.output.csv -> final <ds>.annot.h5ad + figures
Log:     annot/<ds>.annot.pipeline_log.txt (appended each run)
"""

# ╔════════════════════════════════════════════════════════════════════╗
# ║                  ★★★  USER INPUT — EDIT HERE  ★★★                  ║
# ╚════════════════════════════════════════════════════════════════════╝

# ── Main settings ───────────────────────────────────────────────────────
RUN = 1                 # 1 = QC + clustering (or subclustering, see SUBCLUSTER)   |   2 = annotation + final figures
QC_ONLY = False         # True: RUN 1 only writes the QC histograms (qc_histograms.pdf) and stops, before cell QC, Harmony and UMAP; check them, set the cutoffs, then False
RES = 3                 # Leiden resolution -> clustR3
INTEGRATE_BY = "patient"  # Harmony corrects for this obs column ("patient" or "batch"); every donor sits in exactly one batch
SUBCLUSTER = False       # False: QC + clustering from 0raw.h5ad  |  True: only subcluster the saved clusters below
SUBCLUSTER_RES = {}      # {clustR3 cluster: Leiden resolution}, e.g. {"6": 0.8, "8": 1.0}; used when SUBCLUSTER = True
N_THREADS = 32          # CPU threads (on a shared machine keep it moderate)

# ── Other settings ──────────────────────────────────────────────────────
# Cell QC cutoffs, all INCLUSIVE: a cell is kept when nCount, nGene, pctMT are >= the min* value and <= the max* value (None = not applied)
# All off for the first RUN 1: choose them from figures/<ds>.annot.qc_histograms.pdf, then redo RUN 1.
minCount = None         # keep cells with nCount >= minCount  (min UMI per cell, inclusive)
maxCount = None         # keep cells with nCount <= maxCount  (max UMI per cell, inclusive)
minGene  = None         # keep cells with nGene >= minGene  (min genes per cell, inclusive)
maxGene  = None         # keep cells with nGene <= maxGene  (max genes per cell, inclusive)
minPctMT = None         # keep cells with pctMT >= minPctMT  (min % mitochondrial, inclusive)
maxPctMT = None         # keep cells with pctMT <= maxPctMT  (max % mitochondrial, inclusive)

MARKERS = "pbmcMarkers.csv"   # marker file in datasets/pipeline/markers/ (or a full path): panel genes + annotation vocabulary
DOTPLOT_ORDER = None     # L1 groups of MARKERS in dotplot order; None = order of the marker file

# Label columns written by annotateClust (defaults; an atlas whose input already has annotL1 / annotL2 gives other names)
L2_COL, L1_COL = "annotL2", "annotL1"
CONF_COL, FLAG_COL = "annotConf", "annotFlag"

# Figures
UMAP_COLORS = [L2_COL, "clustR3", "patient", "batch", "sex", "ethnicity"]   # figures 1 / 2: row 1 = annotL2 (find bad cells), clustR3, patient; row 2 = batch, sex, ethnicity. Single-valued/missing columns are skipped; legends with > 60 entries are not drawn
FIG3_COLORS = [L1_COL, L2_COL]   # figure 3 (2x2): row 1 unintegrated, row 2 integrated
UMAP_EXTRA_ROW = []      # optional extra row of panels under UMAP_COLORS

# ══════════════════════ END OF USER INPUT ═══════════════════════════════


# ── Setup ───────────────────────────────────────────────────────────────
import os, sys, inspect
for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[v] = str(N_THREADS)              # must be set before numpy / scanpy / torch are imported
import pandas as pd
import scanpy as sc
datasetName = "<ds>"
dataset_dir = "<dataset_dir>"
sys.path.insert(0, "<pipeline_dir>")
import cellPipe as cp
sc.settings.n_jobs = N_THREADS
PANEL = cp.load_markers(MARKERS)                 # {L1: genes} for dotplots and the claude tables
DOTPLOT_ORDER = DOTPLOT_ORDER or list(PANEL)

IN_H5AD = dataset_dir + "0raw/" + datasetName + ".0raw.h5ad"
OUT_DIR = dataset_dir + "annot/"
FIG_DIR = OUT_DIR + "figures/"
prefix, figPrefix = OUT_DIR + datasetName + ".annot", FIG_DIR + datasetName + ".annot"
claudePrefix = OUT_DIR + datasetName + ".claude"
ANNOT_H5AD = prefix + ".h5ad"
CLAUDE_CSV = claudePrefix + ".output.csv"
os.makedirs(OUT_DIR, exist_ok=True); os.makedirs(FIG_DIR, exist_ok=True)

QC = {"minCount": minCount, "maxCount": maxCount, "minGene": minGene, "maxGene": maxGene,
      "minPctMT": minPctMT, "maxPctMT": maxPctMT}
clusterKey = f"clustR{RES:g}"
subKey = clusterKey + "sub"

cp.setup_logger(prefix + ".pipeline_log.txt", datasetName + ".annot", mode="a")
mode = {1: "subclustering" if SUBCLUSTER else "QC + clustering", 2: "annotation + final figures"}[RUN]
cp.log.info(f"===== RUN {RUN}: {mode} ({N_THREADS} threads) =====")
cp.log.info(f"MARKERS = {cp.marker_path(MARKERS)}")
_seed = lambda fn, k="seed": inspect.signature(fn).parameters[k].default
cp.log.info(f"Seeds: PCA {_seed(cp.umapHarmony)}, Harmony {_seed(cp.run_harmony)}, "
            f"neighbours/UMAP {_seed(cp.run_umap)}, Leiden/subsampling {_seed(cp.clustNmarkers)}, "
            f"subcluster stability {_seed(cp.overcluster_checks, 'stability_seeds')} | "
            f"N_THREADS = {N_THREADS} (reproducible at a fixed thread count)")


# ════════════════════════════ RUN 1 ══════════════════════════════════════
def write_template(adata, key):
    """New or still-empty template is (re)written; one with cell types filled in is kept."""
    if os.path.exists(CLAUDE_CSV) and pd.read_csv(CLAUDE_CSV, dtype=str)["celltype"].fillna("").str.strip().ne("").any():
        cp.log.info(f"{CLAUDE_CSV} already has cell types, kept as is: check it still matches the clusters")
    else:
        cp.write_claude_template(adata, CLAUDE_CSV, clusterKey=key)

if RUN == 1 and not SUBCLUSTER:
    cp.log.info(f"QC_ONLY = {QC_ONLY} | QC = {QC} | INTEGRATE_BY = {INTEGRATE_BY} | RES = {RES}")

    # ── 1) Load ─────────────────────────────────────────────────────────
    adata = sc.read_h5ad(IN_H5AD)
    cp.log_summary(adata, "Loaded " + datasetName + ".0raw.h5ad")

    # ── 2) Gene QC + cell QC ────────────────────────────────────────────
    adata = cp.ensure_raw_counts(adata)
    adata = cp.computeQC(adata)                     # nGene, nCount, pctMT, pctRB, pctHB
    adata = cp.clean_genes(adata)                   # drop unexpressed genes, keep first of duplicated symbols
    cp.plot_qc_histograms(adata, figPrefix + ".qc_histograms.pdf", thresholds=QC)
    if QC_ONLY:
        cp.log.info("QC_ONLY = True: QC histograms written, stopping before cell QC, Harmony and UMAP. Set the cutoffs, then QC_ONLY = False and run RUN 1 again")
    else:
        adata = cp.applyQC(adata, **QC)
        cp.log_summary(adata, "After QC")
        cp.check_raw_output(adata)

        # ── 3) Integrate + cluster (no subclustering here) ──────────────────
        adata = cp.umapHarmony(adata, batchKey=INTEGRATE_BY)
        adata = cp.clustNmarkers(adata, res=RES, csvMarkers=claudePrefix + ".markers.csv",
                                 csvAgent=claudePrefix + ".geneexp.csv", markers=PANEL)
        cp.plot_dotplot(adata, figPrefix + f".dotplot_{clusterKey}.png", clusterKey, groupOrder=DOTPLOT_ORDER, markers=PANEL)
        cp.plot_author_annotation(adata, figPrefix + ".figure0_authorAnnotation.png")   # skipped if no author labels

        # ── 4) Save + annotation template ───────────────────────────────────
        adata.write_h5ad(ANNOT_H5AD)
        cp.log_summary(adata, "Saved clustered " + datasetName + ".annot.h5ad")
        write_template(adata, clusterKey)
        cp.log.info("RUN 1 done. Subcluster (SUBCLUSTER = True) or fill in the template, then RUN = 2")

if RUN == 1 and SUBCLUSTER:
    cp.log.info(f"SUBCLUSTER_RES = {SUBCLUSTER_RES}")
    if not SUBCLUSTER_RES:
        raise RuntimeError("SUBCLUSTER = True but SUBCLUSTER_RES is empty: list the clusters to split, e.g. {'6': 0.8}")

    # ── 3b) Subcluster the saved clustering (never reclusters) ──────────
    adata = sc.read_h5ad(ANNOT_H5AD)
    cp.log_summary(adata, "Loaded clustered " + datasetName + ".annot.h5ad")
    if L2_COL in adata.obs:
        raise RuntimeError(f"{datasetName}.annot.h5ad is already final (RUN 2 done): redo RUN 1 with SUBCLUSTER = False first")
    adata = cp.subclustNmarkers(adata, clusterKey, SUBCLUSTER_RES, key_added=subKey,
                                csvMarkers=claudePrefix + ".markers.csv",   # vs whole dataset + vs siblings
                                csvAgent=claudePrefix + ".geneexp.csv", merge=True, markers=PANEL)
    cp.plot_dotplot(adata, figPrefix + f".dotplot_{subKey}.png", subKey, groupOrder=DOTPLOT_ORDER, markers=PANEL)
    adata.write_h5ad(ANNOT_H5AD)
    cp.log_summary(adata, "Saved subclustered " + datasetName + ".annot.h5ad")
    write_template(adata, subKey)
    cp.log.info("Subclustering done. Fill in the template, then RUN = 2")


# ════════════════════════════ RUN 2 ═════════════════════════════════════
if RUN == 2:
    # ── 5) Load + annotate + figures 1, 2 (all cells) ───────────────────
    adata = sc.read_h5ad(ANNOT_H5AD)
    cp.log_summary(adata, "Loaded " + datasetName + ".annot.h5ad")
    annotKey = subKey if subKey in adata.obs else clusterKey               # subclusters if they were made
    adata = cp.annotateClust(adata, CLAUDE_CSV, clusterKey=annotKey, l2=L2_COL, l1=L1_COL, confCol=CONF_COL, flagCol=FLAG_COL)   # annotL2, annotL1, annotConf, annotFlag, qc_std
    allCells = cp.with_removed(adata)                # + lowQual/doublet cells removed by an earlier RUN 2
    n_batch = allCells.obs["batch"].nunique()
    n_pat = allCells.obs["patient"].nunique()
    titles = {c: f"patient ({n_pat} patients)" if c == "patient" else c for c in UMAP_COLORS + UMAP_EXTRA_ROW}
    for basis, fig, name in [("X_umap", "figure1_unintegrated", "unintegrated"),
                             ("X_umap_harmony", "figure2_integrated", f"integrated (Harmony on {INTEGRATE_BY})")]:
        cp.plot_umaps(allCells, [[(basis, c, titles[c]) for c in cols] for cols in [UMAP_COLORS, UMAP_EXTRA_ROW]],
                      figPrefix + f".{fig}.png", f"{datasetName} {name}", labelled=(L2_COL, L1_COL, clusterKey), centered=(clusterKey,))

    # ── 6) Final object + figures (lowQual/doublet removed) ─────────────
    adata = cp.removeLowQual(adata)
    if not cp._is_raw_counts(adata.X):
        cp.log.info("FAILED: .X does not hold raw counts; the final annot.h5ad was NOT written")
        raise ValueError(f"[{datasetName}] .X does not hold raw counts; refusing to write the final "
                         f"annot.h5ad. Normalised values must live in a layer, never in .X")
    cp.log.info("Raw counts in .X: confirmed before the final write")
    adata.write_h5ad(ANNOT_H5AD)
    cp.log_summary(adata, "Saved final " + datasetName + ".annot.h5ad")
    cp.write_meta_csvs(adata, prefix)               # <ds>.annot.sample.csv, <ds>.annot.patient.csv

    cp.plot_umaps(adata, [(b, c, f"{t}: {c}") for b, t in [("X_umap", "unintegrated"), ("X_umap_harmony", f"integrated (Harmony on {INTEGRATE_BY})")]
                          for c in FIG3_COLORS],
                  figPrefix + ".figure3_final.png", f"{datasetName} final (lowQual/doublet removed)", ncol=len(FIG3_COLORS))
    l1 = lambda c: c.split("_")[0][:-1]
    adata.obs[L2_COL] = adata.obs[L2_COL].astype(str).astype("category")
    adata.obs[L2_COL] = adata.obs[L2_COL].cat.reorder_categories(sorted(adata.obs[L2_COL].cat.categories,
        key=lambda c: (DOTPLOT_ORDER.index(l1(c)) if l1(c) in DOTPLOT_ORDER else len(DOTPLOT_ORDER), c)))
    cp.plot_dotplot(adata, figPrefix + ".dotplot_final.png", L2_COL, markers=cp.marker_sections(MARKERS), diagonal=False, unique=False,
                    cd_names=cp.CD_NAMES)   # rows: cell types by lineage; columns: marker-file genes by L1 section (cp.marker_sections)
    cp.log.info("RUN 2 done")
