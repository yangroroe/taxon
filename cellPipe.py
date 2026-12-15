"""
cellPipe.py — shared preprocessing functions for public single-cell datasets (PBMC, scPert).

Raw step (xxx.0raw.py) uses:
    setup_logger, log_summary, ensure_raw_counts, drop_incomplete_samples, check_raw_output, write_meta_csvs

Annotation step (xxx.annot.py) uses:
    computeQC, clean_genes, plot_qc_histograms, applyQC, umapHarmony, clustNmarkers, subclustNmarkers (-> overcluster_checks), plot_dotplot,
    plot_author_annotation, write_claude_template, annotateClust, with_removed, removeLowQual,
    plot_umaps

Column names, embedding keys and labels are the constants below; every function takes them as arguments with these
defaults, so another collection can pass its own.

Contract guaranteed by check_raw_output() for xxx.0raw.h5ad (consumed by xxx.annot.py):
    - X holds raw (integer-valued, non-negative) counts
    - var_names are unique gene symbols
    - obs_names (barcodes) are unique
    - obs has the standard metadata columns with no missing values
"""
import logging
import os
import re
import subprocess
import time
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)
import anndata
warnings.filterwarnings("ignore", category=anndata.ImplicitModificationWarning)   # scanpy colour setup on a view; harmless

# ---------------------------------------------------- constants ---------------------------------------------------- #
SAMPLE, PATIENT, BATCH, AUTHOR = "sample", "patient", "batch", "celltype.author"
META_STD = [SAMPLE, PATIENT, "disease", "subtype", "timepoint", "age", "sex", "tissue", BATCH, "ethnicity"]
META_STD_EXT = META_STD + [AUTHOR]

TARGET_SUM = 1e4
PCA, UMAP, PCA_H, UMAP_H, UMAP_AUTHOR = "X_pca", "X_umap", "X_pca_harmony", "X_umap_harmony", "X_umap_author"
L2, L1, QC_STD = "annotL2", "annotL1", "qc_std"
# obs columns written by later pipeline steps (default names): keeping one of them in computeQC may clash with that step
DOWNSTREAM_KEYS = {"clustR3": "clustNmarkers", "clustR3sub": "subclustNmarkers", L2: "annotateClust", L1: "annotateClust",
                   "annotConf": "annotateClust", "annotFlag": "annotateClust", QC_STD: "annotateClust"}

# Values treated as missing metadata. Placeholders such as "NIL", "na" (unknown age)
# and "U" (unknown sex) are deliberate and count as complete.
MISSING_VALUES = {"", "nan", "none", "null", "<na>"}
NIL = "NIL"

# scanpy QC metric -> our column name
QC_RENAME = {"n_genes_by_counts": "nGene", "total_counts": "nCount",
             "pct_counts_mt": "pctMT", "pct_counts_ribo": "pctRB", "pct_counts_hb": "pctHB"}
MT_PREFIX, RIBO_PREFIX, HB_PATTERN = "MT-", ("RPS", "RPL"), "^HB[^(P)]"

# cutoff name -> metric; "min" cutoffs keep cells >= value, "max" cutoffs keep cells <= value; order = order applied
QC_CUTOFFS = {"minPctMT": "pctMT", "maxPctMT": "pctMT", "minCount": "nCount", "maxCount": "nCount",
              "minGene": "nGene", "maxGene": "nGene"}
QC_ALIASES = {"nUMI1": "minCount", "nUMI2": "maxCount", "nGene": "minGene", "nGene2": "maxGene", "pctMT": "maxPctMT"}
QC_HISTS = [
    ("pctMT",  "Percent mitochondrial counts",      "Mitochondrial content per cell",  False),
    ("pctRB",  "Percent ribosomal counts",          "Ribosomal content per cell",      False),
    ("pctHB",  "Percent hemoglobin counts",         "Hemoglobin content per cell",     False),
    ("nGene",  "Number of genes detected per cell", "Genes detected per cell",         False),
    ("nCount", "Total counts per cell",             "UMI count per cell",              False),
    ("nCount", "Total counts per cell (log scale)", "UMI count per cell (log scale)",  True),
    ("nGene",  "Number of genes detected per cell (log scale)", "Genes detected per cell (log scale)", True),
]
AGENT_QC = ["nGene", "nCount", "pctMT"]

log = logging.getLogger()


# ---------------------------------------------------- logging ---------------------------------------------------- #
def pipeline_version():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        commit = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", here, "status", "--porcelain", "--", os.path.basename(__file__)],
                               capture_output=True, text=True, check=True).stdout.strip()
        return commit + ("+dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unversioned"


def setup_logger(log_path=None, name=None, mode="w"):
    if log_path and mode == "a" and os.path.exists(log_path) and os.path.getsize(log_path) > 0:
        with open(log_path, "a") as f:
            f.write("\n")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s", datefmt="%Y-%m-%d %H:%M:%S",
                        handlers=([logging.FileHandler(log_path, mode=mode)] if log_path else []) + [logging.StreamHandler()],
                        force=True)
    logging.getLogger("harmonypy").setLevel(logging.WARNING)
    log.info(f"{name + ' | ' if name else ''}cellPipe {pipeline_version()}")
    return log


def log_summary(adata, label, cols=(PATIENT, SAMPLE)):
    msg = f"{label}: {adata.n_obs:,} cells, {adata.n_vars:,} genes"
    for c in cols:
        if c in adata.obs.columns:
            msg += f", {adata.obs[c].nunique()} {c}s"
    log.info(msg)


def _is_missing(values):
    s = values.astype(str)
    s = s.apply(lambda c: c.str.strip().str.lower()) if isinstance(s, pd.DataFrame) else s.str.strip().str.lower()
    return s.isin(MISSING_VALUES)


def _lognorm(adata, cells=None, genes=None, target_sum=TARGET_SUM, chunk=100_000):
    rows = np.arange(adata.n_obs) if cells is None else np.flatnonzero(cells) if np.asarray(cells).dtype == bool else np.asarray(cells)
    cols = None if genes is None else [adata.var_names.get_loc(g) for g in genes]
    parts = []
    for i in range(0, len(rows), chunk):
        X = sc.pp.normalize_total(sc.AnnData(sp.csr_matrix(adata.X[rows[i:i + chunk]])), target_sum=target_sum,
                                  inplace=False)["X"].log1p()
        parts.append(X if cols is None else X[:, cols])
    return sp.vstack(parts).tocsr()


# ---------------------------------------------------- raw counts ---------------------------------------------------- #
def _is_raw_counts(mat, n_check=10_000):
    data = mat.data if sp.issparse(mat) else np.asarray(mat).ravel()
    if np.issubdtype(mat.dtype, np.integer):
        return bool(data.size == 0 or data.min() >= 0)
    data = data[data != 0][:n_check]
    return bool(len(data) and (data >= 0).all() and np.allclose(data, np.floor(data)))


def ensure_raw_counts(adata):
    if _is_raw_counts(adata.X):
        log.info("Raw counts: in .X")
        return adata
    matches = [key for key in adata.layers if _is_raw_counts(adata.layers[key])]
    if matches:
        if len(matches) > 1:
            log.info(f"WARNING: multiple layers look like raw counts {matches}; using first: '{matches[0]}'")
        adata.X = adata.layers.pop(matches[0]).copy()
        log.info(f"Raw counts: moved from .layers['{matches[0]}'] to .X")
        return adata
    if adata.raw is not None and _is_raw_counts(adata.raw.X):
        adata.X = adata.raw.to_adata()[:, adata.var_names].X.copy()
        log.info("Raw counts: copied from .raw.X to .X")
        return adata
    raise RuntimeError("[ensure_raw_counts] No raw counts in .X, .layers or .raw.X. Manual inspection required.")


# ---------------------------------------------------- QC ---------------------------------------------------- #
def computeQC(adata, symbol_col=None, mt_prefix=MT_PREFIX, ribo_prefix=RIBO_PREFIX, hb_pattern=HB_PATTERN,
              obs_keep=META_STD_EXT, author=AUTHOR, keepCols=None):
    if keepCols:                                   # extra obs columns to keep on top of obs_keep (e.g. an atlas 0raw's labels)
        obs_keep = list(obs_keep) + [c for c in keepCols if c not in obs_keep]
    if author in obs_keep and author not in adata.obs.columns:
        adata.obs[author] = NIL
        log.info(f"{author}: not provided, set to {NIL}")
    missing = [c for c in obs_keep if c not in adata.obs.columns]
    if missing:
        raise KeyError(f"[computeQC] obs is missing required columns: {missing}")
    clash = {c: DOWNSTREAM_KEYS[c] for c in obs_keep if c in DOWNSTREAM_KEYS}
    if clash:
        log.info("WARNING: [computeQC] keeping columns that later steps write: "
                 + ", ".join(f"{c} ({f})" for c, f in clash.items())
                 + ". Fine if intended, but make sure they are not overwritten: pass other names to the step "
                   "(annotateClust: l2= / l1= / confCol= / flagCol= / qc_std=), and a kept clustR3 / clustR3sub is replaced by "
                   "clustNmarkers / subclustNmarkers.")
    symbols = (adata.var_names.to_series() if symbol_col is None else adata.var[symbol_col]).astype(str)
    adata.var["mt"] = symbols.str.startswith(mt_prefix).values
    adata.var["ribo"] = symbols.str.startswith(tuple(ribo_prefix)).values
    adata.var["hb"] = symbols.str.contains(hb_pattern).values
    if not adata.var["mt"].any():
        log.info(f"WARNING: no genes start with '{mt_prefix}': pctMT is 0 for every cell")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=None, inplace=True)
    adata.obs = adata.obs[list(obs_keep) + list(QC_RENAME)].rename(columns=QC_RENAME)
    return adata


def _qc_cutoffs(thresholds):
    out = {}
    for k, v in (thresholds or {}).items():
        k = QC_ALIASES.get(k, k)
        if k not in QC_CUTOFFS:
            raise KeyError(f"Unknown QC cutoff '{k}'; use one of {list(QC_CUTOFFS)} (or {list(QC_ALIASES)})")
        if v is not None:
            out[k] = v
    return out


def _qc_pass(obs, name, value):
    col = obs[QC_CUTOFFS[name]]
    return col >= value if name.startswith("min") else col <= value


def plot_qc_histograms(adata, path, thresholds=None, bins=50, bins_log=100):
    t = _qc_cutoffs(thresholds)

    def draw(ax, col, xlabel, title, logx):
        x = adata.obs[col].clip(lower=1) if logx else adata.obs[col]
        sns.histplot(x=x, bins=bins_log if logx else bins, log_scale=logx, ax=ax)
        names = [n for n, c in QC_CUTOFFS.items() if c == col and n in t]
        for name in names:
            n_removed = int((~_qc_pass(adata.obs, name, t[name])).sum())
            ax.axvline(t[name], color="red", linestyle="--", linewidth=1,
                       label=f"{name} = {t[name]:g} ({n_removed:,} cells removed)")
        if names:
            ax.legend(loc="upper right", fontsize=9)
        else:
            ax.text(0.98, 0.97, "No cutoff applied", transform=ax.transAxes, ha="right", va="top", fontsize=9,
                    color="dimgray", bbox=dict(boxstyle="round", facecolor="white", edgecolor="lightgray", alpha=0.9))
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Number of cells")
        ax.set_title(title)

    if str(path).lower().endswith(".pdf"):
        with PdfPages(path) as pdf:
            for p in QC_HISTS:
                fig, ax = plt.subplots()
                draw(ax, *p)
                pdf.savefig(fig)
                plt.close(fig)
    else:
        ncol = 4
        nrow = -(-len(QC_HISTS) // ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(5.5 * ncol, 4.5 * nrow), squeeze=False)
        for ax, p in zip(axes.ravel(), QC_HISTS):
            draw(ax, *p)
        for ax in axes.ravel()[len(QC_HISTS):]:
            ax.axis("off")
        fig.suptitle(f"QC metrics, {adata.n_obs:,} cells", fontsize=14)
        plt.tight_layout()
        plt.savefig(path, dpi=120, bbox_inches="tight")
        plt.close(fig)
    log.info(f"Saved {os.path.basename(str(path))}")


def applyQC(adata, minCount=None, maxCount=None, minGene=None, maxGene=None,
            minPctMT=None, maxPctMT=None, keep_barcodes=None, applyQC=True, pltHist=None, **aliases):
    values = {"minPctMT": minPctMT, "maxPctMT": maxPctMT, "minCount": minCount, "maxCount": maxCount,
              "minGene": minGene, "maxGene": maxGene}
    values.update(_qc_cutoffs(aliases))
    metrics = list(QC_RENAME.values())
    if any(m not in adata.obs.columns for m in metrics):
        log.info("QC metrics missing from obs: computing them")
        adata = computeQC(adata, obs_keep=[c for c in adata.obs.columns if c not in metrics])
    if pltHist:
        plot_qc_histograms(adata, pltHist, thresholds=values)
    if not applyQC:
        log.info(f"QC: applyQC=False, metrics only, all {adata.n_obs:,} cells kept")
        return adata
    keep = pd.Series(True, index=adata.obs_names)
    if all(v is None for v in values.values()) and keep_barcodes is None:
        log.info("QC: no cutoffs set, all cells kept")
    for name in QC_CUTOFFS:
        if values[name] is not None:
            keep &= _qc_pass(adata.obs, name, values[name])
            log.info(f"QC {name} = {values[name]}: {int(keep.sum()):,} cells remain")
    if keep_barcodes is not None:
        keep &= adata.obs_names.isin(keep_barcodes)
        log.info(f"QC keep_barcodes ({len(keep_barcodes):,} given): {int(keep.sum()):,} cells remain")
    return adata[keep.values].copy()


# ---------------------------------------------------- genes ---------------------------------------------------- #
def clean_genes(adata, dedup="first"):
    expressed = np.asarray(adata.X.sum(axis=0)).ravel() > 0
    if (~expressed).any():
        log.info(f"Genes: removed {int((~expressed).sum()):,} unexpressed")
        adata = adata[:, expressed].copy()
    dup = adata.var_names[adata.var_names.duplicated(keep=False)].unique().tolist()
    if dup and dedup:
        log.info(f"Genes: {len(dup)} duplicated symbols, kept {dedup}: {dup}")
        adata = adata[:, ~adata.var_names.duplicated(keep=dedup)].copy()
    return adata


# ---------------------------------------------------- metadata ---------------------------------------------------- #
def drop_incomplete_samples(adata, cols=META_STD, sample_col=SAMPLE):
    is_missing = _is_missing(adata.obs[cols])
    bad = is_missing.any(axis=1)
    if not bad.any():
        return adata
    bad_samples = adata.obs.loc[bad.values, sample_col].unique().tolist()
    for s in bad_samples:
        cols_missing = is_missing.loc[(adata.obs[sample_col] == s).values].any(axis=0)
        log.info(f"Dropped sample {s} (incomplete metadata): missing {cols_missing[cols_missing].index.tolist()}")
    return adata[~adata.obs[sample_col].isin(bad_samples)].copy()


def write_meta_csvs(adata, prefix, cols=META_STD, levels=(SAMPLE, PATIENT)):
    meta = adata.obs[cols].reset_index(drop=True)
    sizes = []
    for lev in levels:
        tab = meta.drop_duplicates(subset=lev).reset_index(drop=True)
        tab.to_csv(f"{prefix}.{lev}.csv", index=False)
        sizes.append(f".{lev}.csv ({len(tab)} {lev}s)")
    log.info(f"Saved {os.path.basename(prefix)}" + " and ".join(sizes))


def check_raw_output(adata, cols=META_STD):
    problems = []
    if not _is_raw_counts(adata.X):
        problems.append("X does not hold raw counts")
    for name, idx in [("var_names", adata.var_names), ("obs_names", adata.obs_names)]:
        if idx.duplicated().any():
            problems.append(f"{int(idx.duplicated().sum())} duplicated {name}")
    missing_cols = [c for c in cols if c not in adata.obs.columns]
    if missing_cols:
        problems.append(f"obs missing columns {missing_cols}")
    else:
        n_bad = int(_is_missing(adata.obs[cols]).any(axis=1).sum())
        if n_bad:
            problems.append(f"{n_bad:,} cells with missing metadata")
    if problems:
        raise ValueError("[check_raw_output] 0raw contract violated: " + "; ".join(problems))
    log.info("Output contract: OK")


# ==================================================== PART 2: embedding + integration ==================================================== #
def run_umap(adata, use_rep, umap_key, neighbors_key=None, n_neighbors=15, seed=42, keep_graph=True):
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=n_neighbors, random_state=seed, key_added=neighbors_key)
    stash = adata.obsm.pop(UMAP, None) if umap_key != UMAP else None
    sc.tl.umap(adata, random_state=seed, neighbors_key=neighbors_key or "neighbors")
    adata.obsm[umap_key] = adata.obsm.pop(UMAP)
    if stash is not None:
        adata.obsm[UMAP] = stash
    if not keep_graph:
        p = "" if neighbors_key is None else neighbors_key + "_"
        for key in [p + "connectivities", p + "distances"]:
            adata.obsp.pop(key, None)
        adata.uns.pop(neighbors_key or "neighbors", None)
    log.info(f"[run_umap] {use_rep} -> neighbours (k={n_neighbors}) -> obsm['{umap_key}']"
             + ("" if keep_graph else " (graph discarded)"))
    return adata


def run_harmony(adata, batch_key, use_rep=PCA, key_added=PCA_H, seed=0):
    import harmonypy as hm
    log.info(f"[run_harmony] Start: {adata.obsm[use_rep].shape[1]} PCs x {adata.n_obs:,} cells, "
             f"'{batch_key}' ({adata.obs[batch_key].nunique()} groups)")
    hlog, msgs = logging.getLogger("harmonypy"), []
    keep = logging.Handler()
    keep.emit = lambda record: msgs.append(record.getMessage())
    saved = (hlog.handlers[:], hlog.propagate)
    hlog.handlers, hlog.propagate = [keep], False
    t0 = time.time()
    try:
        ho = hm.run_harmony(adata.obsm[use_rep], adata.obs, batch_key, random_state=seed)
    finally:
        hlog.handlers, hlog.propagate = saved
    log.info(f"[run_harmony] {next((m for m in msgs if m.startswith(('Converged', 'Stopped'))), 'finished')}")
    Z = np.asarray(ho.Z_corr)
    adata.obsm[key_added] = Z if Z.shape[0] == adata.n_obs else Z.T
    log.info(f"[run_harmony] Done in {(time.time() - t0) / 60:.1f} min: obsm['{use_rep}'] corrected by '{batch_key}' "
             f"-> obsm['{key_added}']")
    return adata


def umapHarmony(adata, batchKey=BATCH, nPCs=50, nHVG=2000, nNeighbors=15, scale=True, scale_max=10, target_sum=TARGET_SUM,
                seed=0):
    log_summary(adata, "[umapHarmony] Input")
    for key in [PCA, UMAP]:
        if key in adata.obsm:
            adata.obsm[key + "_author"] = adata.obsm.pop(key)
            log.info(f"[umapHarmony] Author embedding {key} kept as {key}_author")
    if batchKey not in adata.obs.columns:
        raise KeyError(f"[umapHarmony] obs has no column '{batchKey}'")
    n_missing = int(_is_missing(adata.obs[batchKey]).sum())
    if n_missing:
        raise ValueError(f"[umapHarmony] {n_missing:,} cells have a missing '{batchKey}'")
    counts = adata.obs[batchKey].value_counts()
    n_batches = len(counts)
    log.info(f"[umapHarmony] {n_batches} groups in '{batchKey}' "
             f"(cells per group: min {counts.min():,}, median {int(counts.median()):,}, max {counts.max():,})")

    norm = sc.AnnData(_lognorm(adata, target_sum=target_sum), var=pd.DataFrame(index=adata.var_names))
    sc.pp.highly_variable_genes(norm, n_top_genes=nHVG)
    for c in norm.var.columns:
        adata.var[c] = norm.var[c].values
    hvg = adata.var["highly_variable"].values
    sub = sc.AnnData(norm.X[:, hvg])
    del norm
    if scale:
        sc.pp.scale(sub, max_value=scale_max)
    sc.pp.pca(sub, n_comps=nPCs, random_state=seed)
    adata.obsm[PCA], adata.uns["pca"] = sub.obsm[PCA], sub.uns["pca"]
    loadings = np.zeros((adata.n_vars, nPCs))
    loadings[hvg] = sub.varm["PCs"]
    adata.varm["PCs"] = loadings
    vr = sub.uns["pca"]["variance_ratio"]
    log.info(f"[umapHarmony] normalize_total({target_sum:g}) + log1p (not saved; X stays raw); {int(hvg.sum()):,} HVGs -> "
             + (f"scaled (clip {scale_max}) -> " if scale else "not scaled -> ") + f"{nPCs} PCs (variance explained: PC1 {vr[0]:.1%}, all {vr.sum():.1%})")

    adata = run_umap(adata, PCA, UMAP, neighbors_key="unintegrated", n_neighbors=nNeighbors, keep_graph=False)
    if n_batches > 1:
        adata = run_harmony(adata, batchKey)
    else:
        log.info(f"[umapHarmony] WARNING: only 1 batch; Harmony skipped, {PCA_H} = {PCA}")
        adata.obsm[PCA_H] = adata.obsm[PCA].copy()
    adata = run_umap(adata, PCA_H, UMAP_H, n_neighbors=nNeighbors)
    adata.uns["cellPipe_embed"] = {"batch_key": batchKey, "n_batches": n_batches, "n_top_genes": nHVG, "n_pcs": nPCs,
                                   "n_neighbors": nNeighbors, "scale": scale,
                                   "scale_max": scale_max, "harmony": n_batches > 1, "version": pipeline_version()}
    return adata


MAX_PATIENTS_PLOT = 30
LEGEND_MAX = 60
LEGEND_MAX_COLS = 4
LEGEND_ENTRY_PT = 1.5
SHUFFLE_COLS = (PATIENT, BATCH, "sex", "ethnicity")
SHUFFLE_SEED = 0
COUNT_COLS = (BATCH, "sex", "ethnicity")   # legend entries read "F (nPatient = 80)"
SEX_COLORS = {"F": "#ff69b4", "Female": "#ff69b4", "M": "#000080", "Male": "#000080", "U": "#bdbdbd"}
COLUMN_PALETTES = {"sex": SEX_COLORS}
PALETTE_FALLBACK = "#bdbdbd"
PALETTE_MANY = 102


# ==================================================== PART 3: annotation (xxx.annot.py) ==================================================== #
MARKERS_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "markers", "pbmcMarkers.csv")
CLAUDE_COLUMNS = ["cluster", "celltype", "L1", "confidence", "flag", "evidence"]
CLAUDE_FLAGS = {"", "none", "lowqual", "recluster", "cycling"}
DISCARD_LABELS = {"lowqual", "doublet"}


def marker_path(name=None):
    if name is None:
        return MARKERS_CSV
    return name if os.path.isfile(name) else os.path.join(os.path.dirname(MARKERS_CSV), name)


def load_markers(path=None):
    m = pd.read_csv(marker_path(path))
    m = m[m["Dir"].astype(str).str.lower() == "pos"]
    return {l1: list(dict.fromkeys(g["Gene"])) for l1, g in m.groupby("L1", sort=False)}


def marker_sections(path=None, family_chars=4):
    m = pd.read_csv(marker_path(path))
    m = m[m["Dir"].astype(str).str.lower() == "pos"]
    out, shown_lineage, shown_family = {}, set(), {}
    for l1, g in m.groupby("L1", sort=False):
        fam = shown_family.setdefault(str(l1)[:family_chars], set())
        genes = []
        for typ, gene in zip(g["Type"], g["Gene"]):
            if gene in genes or gene in fam or (typ == "lineage" and gene in shown_lineage):
                continue
            genes.append(gene)
        fam.update(genes)
        shown_lineage |= set(g.loc[g["Type"] == "lineage", "Gene"])
        out[l1] = genes
    return out


def _natural_key(label):
    return tuple(int(p) if p.isdigit() else p for p in str(label).split("."))


def _panel(adata, markers=None, groupOrder=None, unique=True):
    markers = load_markers() if markers is None else markers
    if not isinstance(markers, dict):
        markers = {"panel": list(markers)}
    order = [g for g in (groupOrder or []) if g in markers] + [g for g in markers if g not in (groupOrder or [])]
    panel, seen, dropped = {}, set(), []
    for grp in order:
        genes = [g for g in dict.fromkeys(markers[grp]) if not (unique and g in seen)]
        seen.update(genes)
        dropped += [g for g in genes if g not in adata.var_names]
        genes = [g for g in genes if g in adata.var_names]
        if genes:
            panel[grp] = genes
    if dropped:
        log.info(f"[markers] {len(set(dropped))} panel genes not in data: {sorted(set(dropped))}")
    return panel


def _cluster_means(adata, key, genes, target_sum=TARGET_SUM):
    X = _lognorm(adata, genes=genes, target_sum=target_sum)
    groups = adata.obs[key].astype(str)
    cats = pd.Index(pd.unique(groups))
    codes = cats.get_indexer(groups)
    M = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(cats), len(codes)))
    n = np.asarray(M.sum(axis=1)).ravel()[:, None]
    mean = np.asarray((M @ X).todense()) / n
    pct = np.asarray((M @ (X > 0).astype(np.float32)).todense()) / n * 100
    return pd.DataFrame(mean, index=cats, columns=genes), pd.DataFrame(pct, index=cats, columns=genes)


def _rank_markers(adata, key, labels, cells, n_top, target_sum=TARGET_SUM):
    m = sc.AnnData(_lognorm(adata, cells, target_sum=target_sum), obs=pd.DataFrame({key: labels[cells]}, index=adata.obs_names[cells]),
                   var=pd.DataFrame(index=adata.var_names))
    sc.tl.rank_genes_groups(m, key, method="wilcoxon", pts=True)
    df = sc.get.rank_genes_groups_df(m, group=None)
    df = df.sort_values(["group", "scores"], ascending=[True, False]).groupby("group", observed=True).head(n_top)
    return df.rename(columns={"group": key, "names": "gene", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})


def _subsample(rng, labels, groups, n_max, within=None):
    pool = np.arange(len(labels)) if within is None else within
    return np.sort(np.concatenate([rng.choice(pool[labels[pool] == c], size=min(n_max, int((labels[pool] == c).sum())),
                                              replace=False) for c in groups]))


def _agent_table(adata, key, n_total, panel, top_markers, n_nearest=3, n_list=10, parentKey=None, qc_cols=AGENT_QC,
                 patient=PATIENT, author=AUTHOR):
    obs = adata.obs
    g = obs.groupby(key, observed=True)
    tab = pd.DataFrame({"n_cells": g.size()})
    if parentKey:
        tab.insert(0, "parent", [str(c).split(".")[0] for c in tab.index])
        parent_n = obs[parentKey].astype(str).value_counts()
        tab["pct_of_parent"] = [round(n / parent_n[p] * 100, 1) for p, n in zip(tab["parent"], tab["n_cells"])]
    tab["pct_cells"] = (tab["n_cells"] / n_total * 100).round(2)
    if patient in obs.columns:
        tab[f"n_{patient}s"] = g[patient].nunique()
        tab[f"top_{patient}_frac"] = g[patient].agg(lambda x: x.value_counts(normalize=True).iloc[0]).round(3)
    for q in qc_cols:
        if q in obs.columns:
            tab[f"median_{q}"] = g[q].median().round(2)
    if UMAP_H in adata.obsm:
        um = pd.DataFrame(np.asarray(adata.obsm[UMAP_H])[:, :2], index=obs.index, columns=["umap_x", "umap_y"])
        tab[["umap_x", "umap_y"]] = um.groupby(obs[key], observed=True).mean().round(3)
    if PCA_H in adata.obsm:
        pcs = pd.DataFrame(np.asarray(adata.obsm[PCA_H]), index=obs.index).groupby(obs[key], observed=True).mean()
        dist = np.linalg.norm(pcs.values[:, None, :] - pcs.values[None, :, :], axis=2)
        np.fill_diagonal(dist, np.inf)
        near = pd.Series([";".join(pcs.index[np.argsort(r)[:n_nearest]].astype(str)) for r in dist], index=pcs.index.astype(str))
        tab["nearest_clusters"] = near.reindex(tab.index.astype(str)).values
    if author in obs.columns and obs[author].nunique() > 1:
        tab["author_label"] = g[author].agg(lambda x: x.value_counts().index[0])
        tab["author_label_frac"] = g[author].agg(lambda x: x.value_counts(normalize=True).iloc[0]).round(3)
    for col, mk in top_markers.items():
        if mk is not None and len(mk):
            tab[col] = mk.groupby(key, observed=True)["gene"].agg(lambda x: ";".join(x.head(n_list)))
    mean, pct = _cluster_means(adata, key, [x for v in panel.values() for x in v])
    tab = tab.join(mean.round(3).add_suffix("_mean")).join(pct.round(1).add_suffix("_pct"))
    tab = tab.loc[sorted(tab.index, key=_natural_key)]
    tab.index.name = key
    return tab


def clustNmarkers(adata, res=3, csvMarkers=None, csvAgent=None, markers=None, n_top=30, max_cells_per_cluster=1000,
                  n_nearest=3, seed=42, keyPrefix="clustR", use_rep=PCA_H):
    key = f"{keyPrefix}{res:g}"
    if "connectivities" not in adata.obsp:
        log.info(f"[clustNmarkers] No neighbour graph found; computing it on {use_rep}")
        sc.pp.neighbors(adata, use_rep=use_rep, random_state=seed)
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2, directed=False, resolution=res, key_added=key, random_state=seed)
    log.info(f"[clustNmarkers] Leiden res={res} -> {adata.obs[key].nunique()} clusters in obs['{key}']")
    labs = adata.obs[key].astype(str).values
    pick = _subsample(np.random.default_rng(seed), labs, adata.obs[key].cat.categories, max_cells_per_cluster)
    mk = _rank_markers(adata, key, labs, pick, n_top)
    if csvMarkers:
        mk.to_csv(csvMarkers, index=False)
        log.info(f"[clustNmarkers] Top {n_top} markers per cluster -> {csvMarkers}")
    if csvAgent:
        tab = _agent_table(adata, key, adata.n_obs, _panel(adata, markers), {"top_markers": mk}, n_nearest)
        tab.to_csv(csvAgent)
        log.info(f"[clustNmarkers] Agent table ({len(tab)} clusters x {tab.shape[1]} columns) -> {csvAgent}")
    return adata


def subclustNmarkers(adata, clusterKey, subclusters, key_added=None, csvMarkers=None,
                     csvAgent=None, markers=None, n_neighbors=15, n_top=30, max_cells_per_cluster=1000, seed=42,
                     merge=False, res_all=0.8, min_cells=100, min_frac=0.01, global_cells_per_cluster=300, use_rep=PCA_H,
                     checks=True, checksPrefix=None, check_min_markers=10, check_stability=False):
    # checks: run overcluster_checks after splitting -> <checksPrefix>.merge_candidates.csv / .sibling_markers.csv
    # (checksPrefix default: csvMarkers / csvAgent without .markers.csv / .geneexp.csv). Failures only warn.
    key = key_added or clusterKey + "sub"
    parent_lab = adata.obs[clusterKey].astype(str)
    if isinstance(subclusters, str):
        if subclusters != "all":
            raise ValueError("[subclustNmarkers] subclusters must be a dict or 'all'")
        subclusters = {"all": res_all}
    subclusters = {str(k): v for k, v in subclusters.items()}
    if "all" in subclusters:
        base = subclusters.pop("all")
        subclusters = {c: subclusters.get(c, base) for c in sorted(parent_lab.unique(), key=_natural_key)}
    lab = parent_lab.copy()
    rng = np.random.default_rng(seed)
    pcs = np.asarray(adata.obsm[use_rep])
    mks, split, n_folded = [], [], 0
    for parent, res in subclusters.items():
        idx = np.where(parent_lab.values == parent)[0]
        if len(idx) == 0:
            raise ValueError(f"[subclustNmarkers] cluster '{parent}' not found in obs['{clusterKey}']")
        if len(idx) < 2 * min_cells:
            continue
        sub = sc.AnnData(np.zeros((len(idx), 1), dtype=np.float32), obs=pd.DataFrame(index=adata.obs_names[idx]))
        sub.obsm[use_rep] = pcs[idx]
        sc.pp.neighbors(sub, use_rep=use_rep, n_neighbors=min(n_neighbors, len(idx) - 1), random_state=seed)
        sc.tl.leiden(sub, flavor="igraph", n_iterations=2, directed=False, resolution=res, random_state=seed)
        raw = sub.obs["leiden"].astype(str).values
        sizes = pd.Series(raw).value_counts()
        big = sizes[sizes >= max(min_cells, min_frac * len(idx))].index.tolist()
        if len(big) < 2:
            continue
        cent = {b: pcs[idx][raw == b].mean(axis=0) for b in big}
        for s_ in sizes.index.difference(big):
            c = pcs[idx][raw == s_].mean(axis=0)
            raw[raw == s_] = min(big, key=lambda b: np.linalg.norm(cent[b] - c))
            n_folded += 1
        order = list(pd.Series(raw).value_counts().index)
        sublab = np.array([f"{parent}.{order.index(r)}" for r in raw])
        lab.iloc[idx] = sublab
        split.append(f"{parent}->{len(order)}")
        pick = _subsample(rng, lab.values, sorted(set(sublab), key=_natural_key), max_cells_per_cluster, within=idx)
        mks.append(_rank_markers(adata, key, lab.values, pick, n_top))
    cats = sorted(lab.unique(), key=_natural_key)
    adata.obs[key] = pd.Categorical(lab.values, categories=cats)
    adata.uns["subcluster"] = {"clusterKey": clusterKey, "key": key, "resolutions": {k: float(v) for k, v in subclusters.items()}}
    log.info(f"[subclustNmarkers] {len(subclusters)} clusters tried, {len(split)} split ({', '.join(split) or 'none'}), "
             f"{n_folded} small subclusters folded: {parent_lab.nunique()} clusters -> {len(cats)} in obs['{key}']")

    mk_sib = (pd.concat(mks) if mks else pd.DataFrame(columns=[key, "gene"])).assign(reference="sibling subclusters")
    mk_all = None
    if merge:
        pick = _subsample(rng, lab.values, cats, global_cells_per_cluster)
        mk_all = _rank_markers(adata, key, lab.values, pick, n_top).assign(reference="all clusters")
    if csvMarkers:
        mk = pd.concat([mk_all, mk_sib], ignore_index=True) if merge else mk_sib
        mk[key] = mk[key].astype(str)
        mk = mk.iloc[sorted(range(len(mk)), key=lambda i: (_natural_key(mk[key].iat[i]), mk["reference"].iat[i] != "all clusters", i))]
        mk.to_csv(csvMarkers, index=False)
        log.info(f"[subclustNmarkers] Markers {'(vs whole dataset + vs siblings) merged into' if merge else '(vs siblings) ->'} {csvMarkers}")
    is_sub = lab.str.contains(r"\.").values
    if csvAgent and (merge or is_sub.any()):
        tab = _agent_table(adata if merge else adata[is_sub], key, adata.n_obs, _panel(adata, markers),
                           {"top_markers": mk_all, "top_markers_vs_siblings": mk_sib}, parentKey=clusterKey)
        tab.to_csv(csvAgent)
        log.info(f"[subclustNmarkers] Agent table ({len(tab)} rows) -> {csvAgent}")
    if checks and is_sub.any():
        out = checksPrefix or next((re.sub(r"(\.markers|\.geneexp)?\.csv$", "", p) for p in [csvMarkers, csvAgent] if p), None)
        try:
            overcluster_checks(adata, clusterKey, key, prefix=out, min_cells=min_cells, min_frac=min_frac,
                               min_markers=check_min_markers, stability=check_stability, resolutions=subclusters,
                               n_neighbors=n_neighbors, seed=seed, use_rep=use_rep)
        except Exception as e:                     # the checks are advisory: never lose a subclustering pass to them
            log.info(f"WARNING: [overcluster_checks] failed, subclustering output is unaffected: {e!r}")
    return adata


def _jaccard_best(orig, new):
    """For each original label: the best Jaccard overlap with any new label (same cells, same order)."""
    ct = pd.crosstab(pd.Series(orig, name="o"), pd.Series(new, name="n"))
    inter = ct.values
    union = ct.sum(axis=1).values[:, None] + ct.sum(axis=0).values[None, :] - inter
    return pd.Series((inter / union).max(axis=1), index=ct.index)


def overcluster_checks(adata, parentKey, subKey, prefix=None, min_cells=100, min_frac=0.01, min_markers=10,
                       max_cells=2000, padj=0.05, lfc=1.0, min_pct=0.1, n_list=10, stability=False,
                       stability_cells=50_000, stability_seeds=(0, 1, 2), stability_dres=0.2, min_jaccard=0.5,
                       resolutions=None, n_neighbors=15, seed=42, use_rep=PCA_H, target_sum=TARGET_SUM):
    """Flag subclusters that may be over-split: too small, too few DE genes vs the closest sibling, or (optional) unstable.

    Size: n_cells < min_cells or < min_frac of the parent. Distinctness: per parent with >= 2 subclusters, Wilcoxon of every
    sibling pair on log-normalised counts (<= max_cells per subcluster, fixed seed; genes in >= min_pct of either subcluster);
    a pair with < min_markers genes at adj p < padj and |logFC| > lfc is a merge candidate. Stability (stability=True): Leiden
    within each parent on <= stability_cells cells with each seed at res -dres / res / +dres; median best Jaccard < min_jaccard.
    Writes <prefix>.merge_candidates.csv and <prefix>.sibling_markers.csv when prefix is given; returns (candidates, pairs).
    """
    t0 = time.time()
    sub_lab = adata.obs[subKey].astype(str).values
    par_lab = adata.obs[parentKey].astype(str).values
    sizes = pd.Series(sub_lab).value_counts()
    par_n = pd.Series(par_lab).value_counts()
    subs = sorted([s for s in sizes.index if "." in s], key=_natural_key)
    parent_of = {s: par_lab[np.flatnonzero(sub_lab == s)[0]] for s in subs}
    families = {}
    for s in subs:
        families.setdefault(parent_of[s], []).append(s)

    cand = pd.DataFrame({"parent": [parent_of[s] for s in subs], "subcluster": subs,
                         "n_cells": [int(sizes[s]) for s in subs]})
    cand["frac_of_parent"] = (cand["n_cells"] / cand["parent"].map(par_n)).round(4)
    cand["size_flag"] = (cand["n_cells"] < min_cells) | (cand["frac_of_parent"] < min_frac)

    # ── distinctness: sibling pairs ──
    rng = np.random.default_rng(seed)
    rows = []
    for parent, sibs in families.items():
        if len(sibs) < 2:
            continue
        pick = _subsample(rng, sub_lab, sibs, max_cells)
        X = _lognorm(adata, pick, target_sum=target_sum)
        lab = sub_lab[pick]
        pct = pd.DataFrame({s: np.asarray((X[lab == s] > 0).mean(axis=0)).ravel() for s in sibs}, index=adata.var_names)
        for j, ref in enumerate(sibs[:-1]):
            others = sibs[j + 1:]
            keep_cells = np.isin(lab, [ref] + others)
            # genes expressed in >= min_pct of ref or of at least one compared sibling (one gene set per reference)
            genes = (pct[ref] >= min_pct) | (pct[others] >= min_pct).any(axis=1)
            m = sc.AnnData(X[keep_cells][:, genes.values], obs=pd.DataFrame({"g": lab[keep_cells]}),
                           var=pd.DataFrame(index=adata.var_names[genes.values]))
            m.obs["g"] = m.obs["g"].astype("category")
            sc.tl.rank_genes_groups(m, "g", groups=others, reference=ref, method="wilcoxon")
            for a in others:
                df = sc.get.rank_genes_groups_df(m, group=a)
                sig = df[df["pvals_adj"] < padj]
                up = sig[sig["logfoldchanges"] > lfc].sort_values("scores", ascending=False)
                down = sig[sig["logfoldchanges"] < -lfc].sort_values("scores")
                rows.append({"parent": parent, "sub_a": a, "sub_b": ref, "n_cells_a": int(sizes[a]), "n_cells_b": int(sizes[ref]),
                             "n_up": len(up), "n_down": len(down), "n_total": len(up) + len(down),
                             "merge_candidate": len(up) + len(down) < min_markers,
                             "top_up_in_a": ";".join(up["names"].head(n_list)),
                             "top_up_in_b": ";".join(down["names"].head(n_list))})
    pairs = pd.DataFrame(rows, columns=["parent", "sub_a", "sub_b", "n_cells_a", "n_cells_b", "n_up", "n_down", "n_total",
                                        "merge_candidate", "top_up_in_a", "top_up_in_b"])
    t_de = time.time() - t0

    closest, n_closest = {}, {}
    for s in subs:
        p = pairs[(pairs["sub_a"] == s) | (pairs["sub_b"] == s)]
        if len(p):
            r = p.loc[p["n_total"].idxmin()]
            closest[s] = r["sub_b"] if r["sub_a"] == s else r["sub_a"]
            n_closest[s] = int(r["n_total"])
    cand["closest_sibling"] = cand["subcluster"].map(closest).fillna("")
    cand["n_markers_vs_closest"] = cand["subcluster"].map(n_closest).astype("Int64")
    cand["distinct_flag"] = (cand["n_markers_vs_closest"] < min_markers).fillna(False).astype(bool)
    group = {s: s for s in subs}                   # merge_group: siblings linked by merge-candidate pairs (connected components)
    find = lambda s: s if group[s] == s else find(group[s])
    for a, b in pairs.loc[pairs["merge_candidate"], ["sub_a", "sub_b"]].itertuples(index=False):
        group[find(a)] = find(b)
    members = pd.Series({s: find(s) for s in subs})
    members = members.map(members.groupby(members).apply(lambda g: "+".join(sorted(g.index, key=_natural_key))))
    cand["merge_group"] = [m if "+" in m else "" for m in members.reindex(subs)]

    # ── stability (optional) ──
    cand["stability_jaccard"] = np.nan
    if stability:
        pcs = np.asarray(adata.obsm[use_rep])
        res_of = {str(k): float(v) for k, v in (resolutions or adata.uns.get("subcluster", {}).get("resolutions", {})).items()}
        frac = min(1.0, stability_cells / max(sum(int((par_lab == p).sum()) for p in families if len(families[p]) > 1), 1))
        jac = {}
        for parent, sibs in families.items():
            if len(sibs) < 2 or parent not in res_of:
                continue
            idx = np.flatnonzero(par_lab == parent)
            idx = np.sort(rng.choice(idx, size=max(int(len(idx) * frac), min(len(idx), 2 * min_cells)), replace=False))
            sub = sc.AnnData(np.zeros((len(idx), 1), dtype=np.float32))
            sub.obsm[use_rep] = pcs[idx]
            sc.pp.neighbors(sub, use_rep=use_rep, n_neighbors=min(n_neighbors, len(idx) - 1), random_state=seed)
            runs = []
            for s_ in stability_seeds:
                for dr in (-stability_dres, 0.0, stability_dres):
                    sc.tl.leiden(sub, flavor="igraph", n_iterations=2, directed=False, resolution=max(res_of[parent] + dr, 0.05),
                                 random_state=s_, key_added="stab")
                    runs.append(_jaccard_best(sub_lab[idx], sub.obs["stab"].astype(str).values))
            jac.update(pd.concat(runs, axis=1).median(axis=1).to_dict())
        cand["stability_jaccard"] = cand["subcluster"].map(jac).round(3)
    unstable = cand["stability_jaccard"] < min_jaccard

    def suggest(r):
        out = []
        if r["size_flag"]:
            out.append("small")
        if r["distinct_flag"]:
            out.append(f"merge with {r['closest_sibling']}")
        if unstable[r.name]:
            out.append("unstable")
        return "; ".join(out) or "ok"
    cand["suggestion"] = cand.apply(suggest, axis=1) if len(cand) else pd.Series(dtype=str)

    if prefix:
        cand.to_csv(prefix + ".merge_candidates.csv", index=False)
        pairs.to_csv(prefix + ".sibling_markers.csv", index=False)
    flagged = cand[cand["suggestion"] != "ok"]
    log.info(f"[overcluster_checks] {len(subs)} subclusters in {sum(len(v) > 1 for v in families.values())} parents, "
             f"{len(pairs)} sibling pairs: {int(cand['size_flag'].sum())} small, {int(pairs['merge_candidate'].sum())} pairs with "
             f"< {min_markers} DE genes (adj p < {padj}, |logFC| > {lfc})"
             + (f", {int(unstable.sum())} unstable (median Jaccard < {min_jaccard})" if stability else "")
             + f"; DE {t_de / 60:.1f} min, total {(time.time() - t0) / 60:.1f} min"
             + (f" -> {os.path.basename(prefix)}.merge_candidates.csv / .sibling_markers.csv" if prefix else ""))
    for _, r in flagged.iterrows():
        log.info(f"[overcluster_checks]   {r['subcluster']} ({r['n_cells']:,} cells, {r['frac_of_parent']:.1%} of {r['parent']}): "
                 f"{r['suggestion']}" + (f" ({r['n_markers_vs_closest']} DE genes vs {r['closest_sibling']})" if r["closest_sibling"] else ""))
    return cand, pairs


def write_claude_template(adata, path, clusterKey="clustR3"):
    clusters = sorted(adata.obs[clusterKey].astype(str).unique(), key=lambda x: (len(x), x))
    pd.DataFrame({c: clusters if c == CLAUDE_COLUMNS[0] else "" for c in CLAUDE_COLUMNS}).to_csv(path, index=False)
    log.info(f"[write_claude_template] {len(clusters)} clusters -> {path}")


def annotateClust(adata, oupCLAUDE, clusterKey="clustR3", allowedLabels=None, discardLabels=DISCARD_LABELS,
                  l2=L2, l1=L1, qc_std=QC_STD, confCol=None, flagCol=None):
    cluster, celltype, l1col, conf, flag = CLAUDE_COLUMNS[:5]
    confCol = confCol or l2[:-2] + "Conf"     # default: annotL2 -> annotConf / annotFlag; pass names when l2 does not end in "L2"
    flagCol = flagCol or l2[:-2] + "Flag"
    ann = pd.read_csv(oupCLAUDE, dtype=str).fillna("")
    ann.columns = [c.strip() for c in ann.columns]
    if clusterKey in ann.columns and cluster not in ann.columns:
        ann = ann.rename(columns={clusterKey: cluster})
    for col in [cluster, celltype]:
        if col not in ann.columns:
            raise KeyError(f"[annotateClust] {oupCLAUDE} has no '{col}' column")
    for col in CLAUDE_COLUMNS[2:]:
        if col not in ann.columns:
            ann[col] = ""
    ann = ann.apply(lambda s: s.str.strip())
    ann[flag] = ann[flag].str.lower()

    clusters = set(adata.obs[clusterKey].astype(str))
    missing = sorted(clusters - set(ann[cluster]))
    blank = sorted(ann.loc[ann[celltype] == "", cluster])
    if missing or blank:
        raise ValueError(f"[annotateClust] Clusters without a cell type: missing {missing}, blank {blank}")
    extra = sorted(set(ann[cluster]) - clusters)
    if extra:
        log.info(f"[annotateClust] WARNING: clusters in the file but not in the data (ignored): {extra}")
    bad_flags = sorted(set(ann[flag]) - CLAUDE_FLAGS)
    if bad_flags:
        raise ValueError(f"[annotateClust] Unknown flag values {bad_flags}; use none / lowQual / recluster / cycling")
    recl = sorted(ann.loc[ann[flag] == "recluster", cluster])
    if recl:
        raise ValueError(f"[annotateClust] Clusters flagged 'recluster': {recl}. Subclustering is not "
                         "implemented yet; relabel them or remove the flag to continue.")
    if allowedLabels is not None:
        ok = set(allowedLabels) | {x for x in ann[celltype] if x.lower() in discardLabels}
        bad = sorted(set(ann[celltype]) - ok)
        if bad:
            raise ValueError(f"[annotateClust] Labels not in the harmonised vocabulary: {bad}")

    existing = [c for c in [l2, l1, confCol, flagCol, qc_std] if c in adata.obs.columns]
    if existing:
        log.info(f"[annotateClust] WARNING: overwriting existing obs columns {existing} "
                 "(expected when RUN 2 is repeated; if they hold other labels, pass l2= / l1= / confCol= / flagCol= with new names)")
    ann = ann.set_index(cluster)
    cl = adata.obs[clusterKey].astype(str)
    adata.obs[l2] = cl.map(ann[celltype]).values
    given_l1 = cl.map(ann[l1col])
    adata.obs[l1] = np.where(given_l1 != "", given_l1, adata.obs[l2].str.split("_").str[0])
    adata.obs[confCol] = cl.map(ann[conf]).values
    adata.obs[flagCol] = cl.map(ann[flag]).replace("", "none").values
    for c in [l2, l1, confCol, flagCol]:
        adata.obs[c] = adata.obs[c].astype(str).astype("category")
    counts = adata.obs[l2].value_counts()
    log.info(f"[annotateClust] {ann.shape[0]} clusters -> {counts.size} cell types:\n{counts.to_string()}")
    is_low = adata.obs[l2].str.lower().isin(discardLabels) | (adata.obs[flagCol] == "lowqual")
    adata.obs[qc_std] = ~is_low.values
    n_low = int(is_low.sum())
    log.info(f"[annotateClust] {qc_std}: {adata.n_obs - n_low:,} cells pass, {n_low:,} low-quality/doublet")
    return adata




def removeLowQual(adata, qc_std=QC_STD, cols=None, bases=(UMAP, UMAP_H)):
    n0 = adata.n_obs
    gone = adata.obs[qc_std].astype(str).values != "True"
    cols = [c for c in (adata.obs.columns if cols is None else cols) if c in adata.obs and c != qc_std]
    new = {"obs": adata.obs.loc[gone, cols].astype(str)}
    new.update({b: np.asarray(adata.obsm[b])[gone] for b in bases if b in adata.obsm})
    old = adata.uns.get("removed_cells")
    if old is not None and len(old["obs"]):
        new = {k: (pd.concat([old[k], new[k]]).fillna("NA") if k == "obs" else np.vstack([old[k], new[k]])) for k in new}
    adata = adata[~gone].copy()
    del adata.obs[qc_std]
    adata.uns["removed_cells"] = new
    log.info(f"[removeLowQual] Removed {n0 - adata.n_obs:,} lowQual/doublet cells "
             f"({(n0 - adata.n_obs) / n0 * 100:.2f}%); {adata.n_obs:,} remain; {len(new['obs']):,} kept for figures 1/2")
    return adata


def with_removed(adata, qc_std=QC_STD, cols=None, bases=(UMAP, UMAP_H)):
    old = adata.uns.get("removed_cells")
    if old is None or not len(old["obs"]):
        return adata
    cols = [c for c in (adata.obs.columns if cols is None else cols) if c in adata.obs and c != qc_std]
    now = adata.obs[qc_std].astype(str) if qc_std in adata.obs else "True"
    o = pd.concat([adata.obs[cols].astype(str).assign(**{qc_std: now}),
                   old["obs"].reindex(columns=cols).fillna("NA").astype(str).assign(**{qc_std: "False"})])
    o.index = o.index.astype(str)
    plot = sc.AnnData(obs=o)
    for b in bases:
        if b in adata.obsm and b in old:
            plot.obsm[b] = np.vstack([np.asarray(adata.obsm[b]), np.asarray(old[b])])
    log.info(f"[with_removed] figures 1/2 include {len(old['obs']):,} cells removed by an earlier RUN 2")
    return plot


# ---------------------------------------------------- final figures ---------------------------------------------------- #
LEGENDFS, TEXTFS, TITLE_FS = 20, 20, 28
SUPTITLE_FS, SUPTITLE_PAD = 40, 0.35
L1_COLORS = {"LymBC": "#2171b5", "LymT4": "#238b45", "LymT8": "#cb181d", "LymTn": "#6a51a3", "LymNK": "#e6550d",
             "MyeMn": "#8c510a", "MyeDC": "#c51b7d", "Other": "#525252"}
DISCARD_COLOR = "#d9d9d9"
HEALTHY_LABELS = {"healthy", "control", "controls", "hc", "normal", "nil", "none", "ctrl"}
HEALTHY_COLOR = "#bdbdbd"
ORDINAL_COLS = ("subtype", "severity", "timepoint", "who", "stage", "grade")
ORDINAL_CMAP = ["#2c7bb6", "#74add1", "#abd9e9", "#fee090", "#fdae61", "#f46d43", "#d7191c", "#a50026"]

AUTHOR_L1_PATTERNS = [("LymTn", r"(^|_)(gd|tgd)|gdt"), ("LymNK", r"^nk|(^|_)ilc"),
                      ("Other", r"prog|hsc|hspc|platelet|(^|_)rbc|eryth|megak"), ("LymT4", r"treg|^th\d|cd4"),
                      ("LymT8", r"cd8|mait"), ("LymBC", r"^b_|^b$|plasma|bcell"), ("MyeMn", r"mono|macro|neutro"),
                      ("MyeDC", r"(^|_)(c|p|as)?dc\d*(_|$)"), ("LymT4", r"^t(_|$)")]


def author_l1(label, patterns=AUTHOR_L1_PATTERNS):
    return next((l1 for l1, p in patterns if re.search(p, str(label).lower())), "Other")


def annot_palette(labels, markers=None, l1_colors=L1_COLORS, l1_map=None):
    m = pd.read_csv(marker_path(markers))
    l1_of = dict(zip(m["Celltype"], m["L1"]))
    labels = [str(x) for x in labels]
    group = {}
    for lab in labels:
        if lab.lower() in DISCARD_LABELS:
            continue
        l1 = lab if lab in l1_colors else (l1_map or {}).get(lab) or l1_of.get(lab, next((k for k in l1_colors if lab.startswith(k)), lab.split("_")[0]))
        if l1 not in l1_colors:
            return None
        group.setdefault(l1, []).append(lab)
    pal = {lab: DISCARD_COLOR for lab in labels if lab.lower() in DISCARD_LABELS}
    for l1, labs in group.items():
        base = np.array(matplotlib.colors.to_rgb(l1_colors[l1]))
        labs = sorted(labs, key=_natural_key)
        for i, lab in enumerate(labs):
            t = 0.0 if len(labs) == 1 else -0.45 + 0.8 * i / (len(labs) - 1)
            pal[lab] = matplotlib.colors.to_hex(np.clip(base + (1 - base) * -t if t < 0 else base * (1 - t), 0, 1))
    return pal


def ordinal_palette(series, col="", ordinal_cols=ORDINAL_COLS, cmap=ORDINAL_CMAP):
    cats = list(series.cat.categories) if isinstance(series.dtype, pd.CategoricalDtype) else sorted(pd.unique(series.astype(str)))
    rest = [c for c in cats if str(c).strip().lower() not in HEALTHY_LABELS]
    if isinstance(series.dtype, pd.CategoricalDtype) and series.cat.ordered:
        order = rest
    else:
        if str(col).lower() not in ordinal_cols or len(rest) < 2:
            return None
        vals = {}
        for c in rest:
            nums = re.findall(r"\d+", str(c))
            if not nums:
                return None
            d = nums[0]
            run = len(d) > 1 and all(int(b) - int(a) == 1 for a, b in zip(d, d[1:]))
            vals[c] = float(np.mean([int(x) for x in d])) if run else float(d)
        order = sorted(rest, key=lambda c: (vals[c], str(c)))
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("ordinal", cmap) if isinstance(cmap, (list, tuple)) else plt.get_cmap(cmap)
    pal = {c: HEALTHY_COLOR for c in cats if c not in rest}
    for i, c in enumerate(order):
        pal[c] = matplotlib.colors.to_hex(cm(i / max(len(order) - 1, 1)))
    return pal


def _repel_labels(ax, coords, labels, fontsize=TEXTFS, color_of=None, fit=True, inline=False, skip=()):
    coords = np.asarray(coords)[:, :2]
    labels = np.asarray(labels).astype(str)
    x0, y0 = coords.min(axis=0)
    x1, y1 = coords.max(axis=0)
    cx, w, h = (x0 + x1) / 2, x1 - x0, y1 - y0
    anchors = []
    for lab in pd.unique(labels):
        if lab in skip:
            continue
        pts = coords[labels == lab]
        anchors.append((lab, pts[np.argmin(((pts - np.median(pts, axis=0)) ** 2).sum(axis=1))]))
    if inline:
        return [ax.text(x, y, lab, fontsize=fontsize, fontweight="bold", ha="center", va="center", zorder=6, clip_on=False,
                        color="black", path_effects=[pe.withStroke(linewidth=4, foreground="white")]) for lab, (x, y) in anchors]
    step = max(h * fontsize * 1.6 / 72 / 18, h / max(len(anchors), 1) / 2.2) if len(anchors) else 0
    pad = (0.06 if fit else 0.03) * w
    texts = []
    for side in ["left", "right"]:
        sel = sorted([a for a in anchors if (a[1][0] < cx) == (side == "left")], key=lambda a: a[1][1])
        ys = [a[1][1] for a in sel]
        for i in range(1, len(ys)):
            ys[i] = max(ys[i], ys[i - 1] + step)
        if ys and ys[-1] > y1:
            shift = ys[-1] - y1
            ys = [y - shift for y in ys]
            for i in range(len(ys) - 2, -1, -1):
                ys[i] = min(ys[i], ys[i + 1] - step)
        xl = x0 - pad if side == "left" else x1 + pad
        for (lab, (ax_, ay_)), ly in zip(sel, ys):
            rgb = np.array(matplotlib.colors.to_rgb((color_of or {}).get(lab, "black")))
            lum = rgb @ [0.299, 0.587, 0.114]
            ax.plot([ax_, xl], [ay_, ly], color="#444444", lw=1.2, zorder=4, clip_on=fit)
            ax.scatter([ax_], [ay_], s=25, color="black", zorder=5)
            texts.append(ax.text(xl, ly, f" {lab} ", fontsize=fontsize, fontweight="bold", ha="right" if side == "left" else "left",
                                 va="center", zorder=6, clip_on=fit,
                                 color=matplotlib.colors.to_hex(rgb * (0.55 / lum) if lum > 0.55 else rgb)))
    if not fit:
        return texts
    xr = 0.45 * w
    xlo, xhi = x0 - pad - xr, x1 + pad + xr
    ylo, yhi = min(y0, *(a[1][1] for a in anchors)) - step, y1 + step
    half = max(xhi - xlo, yhi - ylo) / 2
    ax.set_xlim((xlo + xhi) / 2 - half, (xlo + xhi) / 2 + half)
    ax.set_ylim((ylo + yhi) / 2 - half, (ylo + yhi) / 2 + half)
    return texts


def plot_umaps(adata, panels, path, title, labelled=(L2, L1), centered=(), ncol=3, max_patients=None, patient=PATIENT,
               shuffle=SHUFFLE_COLS, palettes=COLUMN_PALETTES, count_cols=COUNT_COLS, skip_labels=()):
    groups = panels if panels and isinstance(panels[0], list) else [panels]
    n_pat = adata.obs[patient].nunique() if patient in adata.obs else 0
    single = {c for g in groups for _, c, _ in g if c in adata.obs
              and adata.obs[c].astype(str)[~(_is_missing(adata.obs[c]) | (adata.obs[c].astype(str).str.upper() == NIL))].nunique() < 2}
    skip = {c for g in groups for _, c, _ in g if c not in adata.obs or c in single or (c == patient and max_patients is not None and n_pat > max_patients)}
    if skip:
        log.info(f"[plot_umaps] Not plotted: {sorted(skip)}" + (f" ({sorted(single)}: one value only)" if single else "")
                 + (f" ({n_pat} {patient}s > {max_patients})" if max_patients is not None and n_pat > max_patients and patient in skip else ""))
    rows = [r for g in groups for g_ in [[p for p in g if p[1] not in skip]] for r in (g_[i:i + ncol] for i in range(0, len(g_), ncol))]
    panels = [p for r in rows for p in r]
    plot = sc.AnnData(obs=adata.obs[list({c for _, c, _ in panels})].copy())
    for b in {b for b, _, _ in panels}:
        plot.obsm[b] = np.asarray(adata.obsm[b])
    pals = {}
    for c in {c for _, c, _ in panels}:
        if not (isinstance(plot.obs[c].dtype, pd.CategoricalDtype) and plot.obs[c].cat.ordered):
            plot.obs[c] = plot.obs[c].astype(str).astype("category")
        opal = ordinal_palette(plot.obs[c], c)
        if opal:
            plot.obs[c] = plot.obs[c].cat.reorder_categories(list(opal))
            plot.uns[f"{c}_colors"] = [opal[k] for k in plot.obs[c].cat.categories]
        pal = annot_palette(plot.obs[c].cat.categories) if c in labelled else None
        if pal:
            plot.uns[f"{c}_colors"] = [pal[k] for k in plot.obs[c].cat.categories]
            pals[c] = pal
        if c in palettes:
            plot.uns[f"{c}_colors"] = [palettes[c].get(str(k), PALETTE_FALLBACK) for k in plot.obs[c].cat.categories]
        elif f"{c}_colors" not in plot.uns and len(plot.obs[c].cat.categories) > PALETTE_MANY:
            plot.uns[f"{c}_colors"] = [sc.pl.palettes.default_102[i % PALETTE_MANY] for i in range(len(plot.obs[c].cat.categories))]
        if c in labelled and c not in pals:
            cats = plot.obs[c].cat.categories
            if f"{c}_colors" not in plot.uns:
                base = sc.pl.palettes.default_20 if len(cats) <= 20 else sc.pl.palettes.default_28 if len(cats) <= 28 else sc.pl.palettes.default_102
                plot.uns[f"{c}_colors"] = [base[i % len(base)] for i in range(len(cats))]
            pals[c] = dict(zip(cats, plot.uns[f"{c}_colors"]))
    top, bottom, left, right, hspace = 0.95, 0.02, 0.02, 0.98, 0.12
    H = 22 * len(rows)
    A = (top - bottom) * H / (len(rows) + (len(rows) - 1) * hspace)
    fig, axes = plt.subplots(len(rows), ncol, figsize=(3 * A * ncol, H), squeeze=False)
    fig.subplots_adjust(left=left, right=right, top=top, bottom=bottom, hspace=hspace, wspace=1.0)
    slots = [axes[i, j] for i, r in enumerate(rows) for j in range(len(r))]
    for ax in [axes[i, j] for i, r in enumerate(rows) for j in range(len(r), ncol)]:
        ax.axis("off")
    texts = {}
    for ax, (basis, c, t) in zip(slots, panels):
        if c in labelled:
            view = plot
        elif c in shuffle:
            view = plot[np.random.default_rng(SHUFFLE_SEED).permutation(plot.n_obs)]
        else:
            freq = plot.obs[c].map(plot.obs[c].value_counts()).astype(float).values
            view = plot[np.argsort(-freq, kind="stable")]
        sc.pl.embedding(view, basis=basis, color=c, ax=ax, show=False, frameon=False, size=TEXTFS,
                        legend_loc="right margin" if len(plot.obs[c].cat.categories) <= LEGEND_MAX else None,
                        legend_fontsize=LEGENDFS, sort_order=False)
        texts[ax] = _repel_labels(ax, plot.obsm[basis], plot.obs[c].values, color_of=pals.get(c), fit=False, inline=c in centered, skip=skip_labels) if (c in labelled or c in centered) else []
        ax.set_title(t, fontsize=TITLE_FS)
        ax.set_box_aspect(1)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    over = {}
    for ax, (basis, c, t) in zip(slots, panels):
        box = ax.get_window_extent(rend)
        tb = [x.get_window_extent(rend) for x in texts[ax]]
        lo = max([0] + [(box.x0 - b.x0) / box.width for b in tb])
        hi = max([0] + [(b.x1 - box.x1) / box.width for b in tb])
        h, l = ax.get_legend_handles_labels()
        if h and c in count_cols and patient in adata.obs and c in adata.obs:
            npat = adata.obs.groupby(adata.obs[c].astype(str), observed=True)[patient].nunique()
            l = [f"{k} (nPatient = {npat.get(k, 0)})" for k in l]
        if h:
            rows_fit = max(1, int(box.height / (LEGENDFS * LEGEND_ENTRY_PT * fig.dpi / 72)))
            leg = ax.legend(h, l, ncol=min(LEGEND_MAX_COLS, max(1, -(-len(l) // rows_fit))), loc="center left",
                            bbox_to_anchor=(1.0 + hi + 0.02, 0.5), fontsize=LEGENDFS, frameon=False, markerscale=2)
            hi += 0.02 + leg.get_window_extent(rend).width / box.width
        over[ax] = (lo, hi)
    cols = [[over[axes[i, j]] for i, r_ in enumerate(rows) if j < len(r_)] for j in range(ncol)]
    gap = max([0.05] + [max(o[1] for o in cols[j]) + max(o[0] for o in cols[j + 1]) + 0.05
                        for j in range(ncol - 1) if cols[j] and cols[j + 1]])
    fig.set_size_inches((ncol + (ncol - 1) * gap) * A / (right - left), H)
    fig.subplots_adjust(wspace=gap)
    for ax in slots:
        ax.apply_aspect()
    y_top = max(ax.get_position().y1 for ax in slots) + (TITLE_FS * 1.25 + plt.rcParams["axes.titlepad"]) / 72 / fig.get_figheight()
    fig.suptitle(f"{title}: {plot.n_obs:,} cells", fontsize=SUPTITLE_FS, fontweight="bold", y=y_top + SUPTITLE_PAD / fig.get_figheight(), va="bottom")
    plt.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    log.info(f"[plot_umaps] Saved {path}")


def plot_cluster_umap(adata, path, clusterKey, bases=(UMAP, UMAP_H), titles=None, name=None):
    bases = [b for b in bases if b in adata.obsm]
    if clusterKey not in adata.obs or not bases:
        log.info(f"[plot_cluster_umap] '{clusterKey}' or its UMAPs missing: skipped")
        return
    names = titles or {UMAP: "unintegrated", UMAP_H: "integrated (Harmony)", UMAP_AUTHOR: "author UMAP"}
    plot = sc.AnnData(obs=adata.obs[[clusterKey]].astype(str).copy())
    for b in bases:
        plot.obsm[b] = np.asarray(adata.obsm[b])[:, :2]
    plot_umaps(plot, [(b, clusterKey, f"{names.get(b, b)}: {clusterKey}") for b in bases], path,
               name or f"{clusterKey} ({adata.obs[clusterKey].nunique()} clusters)",
               labelled=(clusterKey,), centered=(clusterKey,), ncol=len(bases))


def plot_subcluster_candidates(adata, path, clusterKey, subclusters, bases=(UMAP, UMAP_H), other="other", other_color="#d9d9d9"):
    ids = [str(k) for k in subclusters]
    bases = [b for b in bases if b in adata.obsm]
    if clusterKey not in adata.obs or not bases or not ids:
        log.info(f"[plot_subcluster_candidates] '{clusterKey}', UMAPs or clusters missing: skipped")
        return
    col = f"{clusterKey}_toSplit"
    lab = adata.obs[clusterKey].astype(str)
    plot = sc.AnnData(obs=pd.DataFrame({col: np.where(lab.isin(ids), lab, other)}, index=adata.obs_names))
    for b in bases:
        plot.obsm[b] = np.asarray(adata.obsm[b])[:, :2]
    cols = sc.pl.palettes.default_20
    pal = {k: cols[i % len(cols)] for i, k in enumerate(ids)}
    pal[other] = other_color
    names = {UMAP: "unintegrated", UMAP_H: "integrated (Harmony)"}
    n = int(lab.isin(ids).sum())
    plot_umaps(plot, [(b, col, f"{names.get(b, b)}: clusters to subcluster") for b in bases], path,
               f"{clusterKey} clusters to subcluster ({len(ids)} clusters, {n:,} cells)",
               palettes={col: pal}, centered=(col,), skip_labels=(other,), ncol=len(bases))   # cluster numbers at centroids, none on grey other


def plot_subclusters(adata, path, clusterKey, subKey, subclusters, bases=(UMAP, UMAP_H), other="other", other_color="#d9d9d9"):
    """Only the subclusters of the split clusters are coloured (shades of the parent colour used in plot_subcluster_candidates); everything else is grey."""
    ids = [str(k) for k in subclusters]
    bases = [b for b in bases if b in adata.obsm]
    if subKey not in adata.obs or not bases or not ids:
        log.info(f"[plot_subclusters] {subKey}, UMAPs or clusters missing: skipped")
        return
    lab = adata.obs[subKey].astype(str)
    parent = lab.str.split(".").str[0]
    hit = parent.isin(ids) & lab.str.contains(".", regex=False)
    col = f"{subKey}_split"
    plot = sc.AnnData(obs=pd.DataFrame({col: np.where(hit, lab, other)}, index=adata.obs_names))
    for b in bases:
        plot.obsm[b] = np.asarray(adata.obsm[b])[:, :2]
    base_cols = sc.pl.palettes.default_20
    pal = {other: other_color}
    for i, k in enumerate(ids):
        subs = sorted({x for x in lab[hit & (parent == k)].unique()}, key=lambda x: int(x.split(".")[1]))
        rgb = np.array(matplotlib.colors.to_rgb(base_cols[i % len(base_cols)]))
        for j, x in enumerate(subs):
            f = j / max(len(subs) - 1, 1)               # 0 = darkest ... 1 = lightest shade of the parent colour
            pal[x] = matplotlib.colors.to_hex(rgb * (0.7 + 0.3 * f) if f < 0.4 else rgb + (1 - rgb) * (f - 0.4) * 0.9)
    names = {UMAP: "unintegrated", UMAP_H: "integrated (Harmony)"}
    plot_umaps(plot, [(b, col, f"{names.get(b, b)}: subclusters") for b in bases], path,
               f"{subKey}: {int(hit.sum()):,} cells in {hit.groupby(parent).any().sum()} split clusters",
               palettes={col: pal}, centered=(col,), skip_labels=(other,), ncol=len(bases))


def plot_author_annotation(adata, path, col=AUTHOR, bases=(UMAP_AUTHOR, UMAP, UMAP_H)):
    if col not in adata.obs or (_is_missing(adata.obs[col]) | (adata.obs[col].astype(str).str.strip().str.upper() == NIL)).all():
        log.info(f"[plot_author_annotation] No author cell types in obs['{col}']: figure0 skipped")
        return
    bases = [b for b in bases if b in adata.obsm]
    if not bases:
        log.info("[plot_author_annotation] No UMAP in obsm: figure0 skipped")
        return
    where = {UMAP_AUTHOR: "author UMAP", UMAP: "unintegrated", UMAP_H: "integrated (Harmony)"}
    log.info("[plot_author_annotation] Drawn on: " + ", ".join(where.get(b, b) for b in bases)
             + ("" if UMAP_AUTHOR in bases else f" (no {UMAP_AUTHOR} in obsm)"))
    plot = sc.AnnData(obs=adata.obs[[col]].astype(str).copy())
    for b in bases:
        plot.obsm[b] = np.asarray(adata.obsm[b])[:, :2]
    cats = sorted(plot.obs[col].unique())
    pal = annot_palette(cats, l1_map={c: author_l1(c) for c in cats})
    plot_umaps(plot, [(b, col, f"{where.get(b, b)}: {col}") for b in bases], path,
               f"Author annotation ({adata.obs[col].nunique()} types)", labelled=(col,),
               palettes={col: pal}, ncol=len(bases))


CD_NAMES = {"FCGR3A": "CD16", "NCAM1": "CD56", "IL2RA": "CD25", "IL3RA": "CD123", "IL7R": "CD127", "SELL": "CD62L",
            "KLRD1": "CD94", "KLRB1": "CD161", "KLRC1": "NKG2A", "KLRC2": "NKG2C", "KIT": "CD117", "TNFRSF4": "OX40",
            "TNFRSF13B": "TACI", "TNFRSF17": "BCMA", "CLEC4C": "CD303", "LILRA4": "ILT7", "CD1C": "BDCA1", "CLEC9A": "CD370",
            "FCER1A": "FcERIa", "TRAV1-2": "Va7.2", "FCGR3B": "CD16b", "CSF3R": "CD114", "GP9": "CD42a", "PF4": "CXCL4",
            "PPBP": "CXCL7", "MS4A1": "CD20", "FCER2": "CD23"}


def plot_dotplot(adata, path, groupby, markers=None, groupOrder=None, cells=None, target_sum=TARGET_SUM, diagonal=True,
                 unique=True, cd_names=None):
    panel = _panel(adata, markers, groupOrder, unique=unique)
    genes = list(dict.fromkeys(g for v in panel.values() for g in v))
    sub = adata if cells is None else adata[np.asarray(cells)]
    labels = sub.obs[groupby].astype(str)
    if diagonal:
        mean, _ = _cluster_means(sub, groupby, genes, target_sum=target_sum)
        scaled = (mean - mean.min()) / (mean.max() - mean.min()).replace(0, 1)
        score = pd.DataFrame({grp: scaled[v].mean(axis=1) for grp, v in panel.items()})
        best = score.idxmax(axis=1)
        rank = best.map({grp: i for i, grp in enumerate(panel)})
        order = sorted(score.index, key=lambda c: (rank[c], -score.loc[c, best[c]]))
    else:
        cats = sub.obs[groupby].cat.categories if isinstance(sub.obs[groupby].dtype, pd.CategoricalDtype) else sorted(labels.unique())
        order = [str(c) for c in cats if str(c) in set(labels)]
    name = {g: f"{g} ({cd_names[g]})" if cd_names and g in cd_names else g for g in genes}
    plot = sc.AnnData(X=_lognorm(sub, genes=genes, target_sum=target_sum), var=pd.DataFrame(index=[name[g] for g in genes]),
                      obs=pd.DataFrame({groupby: pd.Categorical(labels.values, categories=order)}, index=sub.obs_names))
    var_names = {grp: [name[g] for g in v] for grp, v in panel.items()}
    if not isinstance(markers, dict):
        var_names = [name[g] for g in markers if g in name]
    sc.pl.dotplot(plot, var_names, groupby=groupby, standard_scale="var", show=False,
                  return_fig=True).savefig(path, dpi=120, bbox_inches="tight")
    plt.close("all")
    log.info(f"[plot_dotplot] {len(order)} groups{' (diagonal)' if diagonal else ''} by {' > '.join(panel)} -> Saved {path}")