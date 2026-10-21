"""
cellPipe.py — shared preprocessing functions for public single-cell datasets (PBMC, scPert).

Raw step (xxx.0raw.py) uses:
    setup_logger, log_summary, ensure_raw_counts, computeQC, plot_qc_histograms,
    remove_unexpressed_genes, dedup_genes, drop_incomplete_samples, applyQC,
    check_raw_output, write_meta_csvs

Annotation step (xxx.annot.py) uses:
    applyQC, umapHarmony, clustNmarkers, plot_integration, subclustNmarkers, write_claude_template, annotateClust

Embedding building blocks (used by umapHarmony):
    keep_author_embeddings, check_batch, normalise_log, hvg_pca, run_umap,
    run_harmony, embedHarmony, plot_embeddings

Contract guaranteed by check_raw_output() for xxx.0raw.h5ad (consumed by xxx.annot.py):
    - X holds raw (integer-valued, non-negative) counts
    - var_names are unique gene symbols
    - obs_names (barcodes) are unique
    - obs has the standard metadata columns with no missing values
    - only QC-passed cells are kept
"""
import logging
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
import warnings
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)   # scanpy rank_genes_groups spam

# ---------------------------------------------------- constants ---------------------------------------------------- #
META_STD = ["sample", "patient", "disease", "subtype", "timepoint",
            "age", "sex", "tissue", "batch", "ethnicity"]
META_STD_EXT = META_STD + ["celltype.author"]

# scanpy QC metric -> our column name
QC_RENAME = {
    "n_genes_by_counts": "nGene",
    "total_counts":      "nCount",
    "pct_counts_mt":     "pctMT",
    "pct_counts_ribo":   "pctRB",
    "pct_counts_hb":     "pctHB",
}

# Values treated as missing metadata. Placeholders such as "NIL", "na" (unknown age)
# and "U" (unknown sex) are deliberate and count as complete.
MISSING_VALUES = {"", "nan", "none", "null", "<na>"}

log = logging.getLogger()


# ---------------------------------------------------- logging ---------------------------------------------------- #
def pipeline_version():
    """Git commit of the folder holding cellPipe.py ('+dirty' if it has uncommitted
    changes), or 'unversioned' if it is not a git repository."""
    import os
    import subprocess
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
    """Log to stdout and, if log_path is given, to that file. mode="w" overwrites the file on each
    run (it describes the latest run); mode="a" appends each run to it, after a blank line, so the
    file keeps the history of every run. First line of each run: name and cellPipe version, e.g.
    'Su20.0raw | cellPipe 516855b'. Returns the root logger."""
    import os
    if log_path and mode == "a" and os.path.exists(log_path) and os.path.getsize(log_path) > 0:
        with open(log_path, "a") as f:
            f.write("\n")
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=([logging.FileHandler(log_path, mode=mode)] if log_path else []) + [logging.StreamHandler()],
        force=True,
    )
    logging.getLogger("harmonypy").setLevel(logging.WARNING)
    logger = logging.getLogger()
    logger.info(f"{name + ' | ' if name else ''}cellPipe {pipeline_version()}")
    return logger


def log_summary(adata, label):
    """One-line summary of cells, genes, patients and samples."""
    msg = f"{label}: {adata.n_obs:,} cells, {adata.n_vars:,} genes"
    if "patient" in adata.obs.columns:
        msg += f", {adata.obs['patient'].nunique()} patients"
    if "sample" in adata.obs.columns:
        msg += f", {adata.obs['sample'].nunique()} samples"
    log.info(msg)


# ---------------------------------------------------- raw counts ---------------------------------------------------- #
def _is_raw_counts(mat, n_check=10_000):
    """True if the matrix looks like raw counts: non-negative and integer-valued.
    Float dtypes are accepted (some datasets store raw counts as float)."""
    if np.issubdtype(mat.dtype, np.integer):
        data = mat.data if sp.issparse(mat) else np.asarray(mat).ravel()
        return bool(data.size == 0 or data.min() >= 0)
    data = mat.data if sp.issparse(mat) else np.asarray(mat).ravel()
    data = data[data != 0][:n_check]  # non-zero values only
    if len(data) == 0:
        return False
    return bool((data >= 0).all() and np.allclose(data, np.floor(data)))


def ensure_raw_counts(adata):
    """Find raw counts in .X, .layers or .raw.X and place them in .X.
    Raises RuntimeError if no slot holds raw counts."""
    # 1) .X
    if _is_raw_counts(adata.X):
        log.info("Raw counts: in .X")
        return adata

    # 2) .layers (all keys)
    matches = [key for key in adata.layers if _is_raw_counts(adata.layers[key])]
    if matches:
        if len(matches) > 1:
            log.info(f"WARNING: multiple layers look like raw counts {matches}; "
                     f"using first: '{matches[0]}'")
        key = matches[0]
        adata.X = adata.layers[key].copy()
        del adata.layers[key]
        log.info(f"Raw counts: moved from .layers['{key}'] to .X")
        return adata

    # 3) .raw.X
    if adata.raw is not None:
        if _is_raw_counts(adata.raw.X):
            adata.X = adata.raw.to_adata()[:, adata.var_names].X.copy()
            log.info("Raw counts: copied from .raw.X to .X")
            return adata

    raise RuntimeError("[ensure_raw_counts] No raw counts in .X, .layers or .raw.X. Manual inspection required.")


# ---------------------------------------------------- QC ---------------------------------------------------- #
def computeQC(adata, symbol_col=None, mt_prefix="MT-", obs_keep=META_STD_EXT):
    """Compute nGene, nCount, pctMT, pctRB, pctHB per cell.

    symbol_col: var column holding gene symbols (e.g. "feature_name" for CELLxGENE files);
                None = use var_names. Use "Mt-" as mt_prefix for mouse.
    obs_keep:   metadata columns kept in obs; all other obs columns are dropped.
                celltype.author is set to "NIL" if absent (no author annotation).
    """
    if "celltype.author" in obs_keep and "celltype.author" not in adata.obs.columns:
        adata.obs["celltype.author"] = "NIL"
        log.info("celltype.author: not provided, set to NIL")
    missing = [c for c in obs_keep if c not in adata.obs.columns]
    if missing:
        raise KeyError(f"[computeQC] obs is missing required columns: {missing}")

    symbols = (adata.var_names.to_series() if symbol_col is None else adata.var[symbol_col]).astype(str)
    adata.var["mt"] = symbols.str.startswith(mt_prefix).values                 # mitochondrial genes
    adata.var["ribo"] = symbols.str.startswith(("RPS", "RPL")).values          # ribosomal genes
    adata.var["hb"] = symbols.str.contains("^HB[^(P)]").values                 # hemoglobin genes
    if not adata.var["mt"].any():
        log.info(f"WARNING: no genes start with '{mt_prefix}': pctMT is 0 for every cell")

    # percent_top=None: skip the top-N-gene columns (unused, and they fail on small gene sets)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=None, inplace=True)
    adata.obs = adata.obs[list(obs_keep) + list(QC_RENAME)].rename(columns=QC_RENAME)
    return adata


QC_HISTS = [
    ("pctMT",  "Percent mitochondrial counts",      "Mitochondrial content per cell"),
    ("pctRB",  "Percent ribosomal counts",          "Ribosomal content per cell"),
    ("pctHB",  "Percent hemoglobin counts",         "Hemoglobin content per cell"),
    ("nGene",  "Number of genes detected per cell", "Genes detected per cell"),
    ("nCount", "Total counts per cell",             "UMI count per cell"),
]

# cutoff name -> rule returning the cells that PASS (inclusive); order = order applied
QC_RULES = {
    "minPctMT": lambda o, v: o["pctMT"] >= v,
    "maxPctMT": lambda o, v: o["pctMT"] <= v,
    "minCount": lambda o, v: o["nCount"] >= v,
    "maxCount": lambda o, v: o["nCount"] <= v,
    "minGene":  lambda o, v: o["nGene"] >= v,
    "maxGene":  lambda o, v: o["nGene"] <= v,
}
# annotation-step names accepted as aliases (nUMI1 = min UMI, nUMI2 = max UMI, nGene = min genes,
# nGene2 = max genes, pctMT = max % mitochondrial)
QC_ALIASES = {"nUMI1": "minCount", "nUMI2": "maxCount", "nGene": "minGene",
              "nGene2": "maxGene", "pctMT": "maxPctMT"}


def _qc_cutoffs(thresholds):
    """QC dict -> {standard name: value} for the cutoffs that are set (None values dropped).
    Accepts the aliases in QC_ALIASES; raises on unknown names."""
    out = {}
    for k, v in (thresholds or {}).items():
        k = QC_ALIASES.get(k, k)
        if k not in QC_RULES:
            raise KeyError(f"Unknown QC cutoff '{k}'; use one of {list(QC_RULES)} (or {list(QC_ALIASES)})")
        if v is not None:
            out[k] = v
    return out


def plot_qc_histograms(adata, path, thresholds=None):
    """QC histograms: pctMT, pctRB, pctHB, nGene, nCount, plus nCount and nGene on a log x-axis.
    thresholds: QC dict as passed to applyQC (None values = not applied); cutoffs are drawn as
    dashed red lines, labelled with the cutoff and the cells it removes on its own. Panels
    without a cutoff say "No cutoff applied".
    path ending in .pdf -> one page per histogram; any other extension (.png) -> one grid figure."""
    t = _qc_cutoffs(thresholds)
    cutoff_names = {"pctMT": ["minPctMT", "maxPctMT"], "nGene": ["minGene", "maxGene"], "nCount": ["minCount", "maxCount"]}
    panels = [(col, xlabel, title, False) for col, xlabel, title in QC_HISTS]
    panels += [("nCount", "Total counts per cell (log scale)", "UMI count per cell (log scale)", True),
               ("nGene", "Number of genes detected per cell (log scale)", "Genes detected per cell (log scale)", True)]

    def draw(ax, col, xlabel, title, logx):
        if logx:
            sns.histplot(x=adata.obs[col].clip(lower=1), bins=100, log_scale=True, ax=ax)
        else:
            sns.histplot(x=adata.obs[col], bins=50, ax=ax)
        drawn = False
        for name in cutoff_names.get(col, []):
            if name not in t:
                continue
            n_removed = int((~QC_RULES[name](adata.obs, t[name])).sum())
            ax.axvline(t[name], color="red", linestyle="--", linewidth=1,
                       label=f"{name} = {t[name]:g} ({n_removed:,} cells removed)")
            drawn = True
        if drawn:
            ax.legend(loc="upper right", fontsize=9)
        else:
            ax.text(0.98, 0.97, "No cutoff applied", transform=ax.transAxes, ha="right", va="top",
                    fontsize=9, color="dimgray",
                    bbox=dict(boxstyle="round", facecolor="white", edgecolor="lightgray", alpha=0.9))
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Number of cells")
        ax.set_title(title)

    if str(path).lower().endswith(".pdf"):
        with PdfPages(path) as pdf:
            for p in panels:
                fig, ax = plt.subplots()
                draw(ax, *p)
                pdf.savefig(fig)
                plt.close(fig)
    else:
        fig, axes = plt.subplots(2, 4, figsize=(22, 9))
        for ax, p in zip(axes.ravel(), panels):
            draw(ax, *p)
        axes.ravel()[-1].axis("off")
        fig.suptitle(f"QC metrics, {adata.n_obs:,} cells", fontsize=14)
        plt.tight_layout()
        plt.savefig(path, dpi=120, bbox_inches="tight")
        plt.close(fig)
    log.info(f"Saved {str(path).rsplit('/', 1)[-1]}")


def applyQC(adata, minCount=None, maxCount=None, minGene=None, maxGene=None,
            minPctMT=None, maxPctMT=None, keep_barcodes=None, applyQC=True, pltHist=None, **aliases):
    """Apply cell QC cutoffs (inclusive) one at a time, logging each cutoff and the cells
    remaining after it. None = cutoff not applied. Aliases nUMI1, nUMI2, nGene, nGene2, pctMT
    (annotation-step names) are accepted.
    Computes nGene/nCount/pctMT/pctRB/pctHB first if they are not in obs.
    keep_barcodes: optional extra dataset-specific filter (e.g. outlier removal).
    applyQC=False: metrics (and histograms) only, no cells removed.
    pltHist: histogram file (.pdf pages or .png grid) with the cutoffs drawn."""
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
    for name, rule in QC_RULES.items():
        value = values[name]
        if value is None:
            continue
        keep &= rule(adata.obs, value)
        log.info(f"QC {name} = {value}: {int(keep.sum()):,} cells remain")
    if keep_barcodes is not None:
        keep &= adata.obs_names.isin(keep_barcodes)
        log.info(f"QC keep_barcodes ({len(keep_barcodes):,} given): {int(keep.sum()):,} cells remain")
    return adata[keep.values].copy()


# ---------------------------------------------------- genes ---------------------------------------------------- #
def remove_unexpressed_genes(adata):
    """Drop genes with zero total counts."""
    expressed = np.asarray(adata.X.sum(axis=0)).ravel() > 0
    if (~expressed).any():
        log.info(f"Genes: removed {int((~expressed).sum()):,} unexpressed")
    return adata[:, expressed].copy()


def dedup_genes(adata, keep="first"):
    """Keep one entry per duplicated gene symbol (var_names)."""
    dup = adata.var_names[adata.var_names.duplicated(keep=False)].unique().tolist()
    if dup:
        log.info(f"Genes: {len(dup)} duplicated symbols, kept {keep}: {dup}")
        adata = adata[:, ~adata.var_names.duplicated(keep=keep)].copy()
    return adata


# ---------------------------------------------------- metadata ---------------------------------------------------- #
def drop_incomplete_samples(adata, cols=META_STD, sample_col="sample"):
    """Drop every sample that has a missing value in any required metadata column."""
    vals = adata.obs[cols].astype(str).apply(lambda s: s.str.strip().str.lower())
    is_missing = vals.isin(MISSING_VALUES)
    bad = is_missing.any(axis=1)
    if not bad.any():
        return adata
    bad_samples = adata.obs.loc[bad.values, sample_col].unique().tolist()
    for s in bad_samples:
        in_s = (adata.obs[sample_col] == s).values
        cols_missing = is_missing.loc[in_s].any(axis=0)
        log.info(f"Dropped sample {s} (incomplete metadata): missing {cols_missing[cols_missing].index.tolist()}")
    adata = adata[~adata.obs[sample_col].isin(bad_samples)].copy()
    return adata


def write_meta_csvs(adata, prefix, cols=META_STD):
    """Write <prefix>.sample.csv (one row per sample) and <prefix>.patient.csv
    (one row per patient) from the cells in adata."""
    meta = adata.obs[cols].reset_index(drop=True)
    meta_sample = meta.drop_duplicates(subset="sample").reset_index(drop=True)
    meta_patient = meta.drop_duplicates(subset="patient").reset_index(drop=True)
    meta_sample.to_csv(prefix + ".sample.csv", index=False)
    meta_patient.to_csv(prefix + ".patient.csv", index=False)
    log.info(f"Saved {prefix.rsplit('/', 1)[-1]}.sample.csv ({len(meta_sample)} samples) "
             f"and .patient.csv ({len(meta_patient)} patients)")


# ---------------------------------------------------- output contract ---------------------------------------------------- #
def check_raw_output(adata, cols=META_STD):
    """Raise if adata does not meet the 0raw.h5ad contract (see module docstring)."""
    problems = []
    if not _is_raw_counts(adata.X):
        problems.append("X does not hold raw counts")
    if adata.var_names.duplicated().any():
        problems.append(f"{int(adata.var_names.duplicated().sum())} duplicated var_names")
    if adata.obs_names.duplicated().any():
        problems.append(f"{int(adata.obs_names.duplicated().sum())} duplicated obs_names")
    missing_cols = [c for c in cols if c not in adata.obs.columns]
    if missing_cols:
        problems.append(f"obs missing columns {missing_cols}")
    else:
        vals = adata.obs[cols].astype(str).apply(lambda s: s.str.strip().str.lower())
        n_bad = int(vals.isin(MISSING_VALUES).any(axis=1).sum())
        if n_bad:
            problems.append(f"{n_bad:,} cells with missing metadata")
    if problems:
        raise ValueError("[check_raw_output] 0raw contract violated: " + "; ".join(problems))
    log.info("Output contract: OK")


# ==================================================== PART 2: embedding + integration ==================================================== #
# Follows Step 5 of the original pipeline: normalise_total(1e4) -> log1p -> 2,000 HVG -> PCA (no scaling)
# -> unintegrated neighbours/UMAP and Harmony neighbours/UMAP on `batch`. Stops before clustering/annotation.
# Differences from the original, by design:
#   - X keeps raw counts; log-normalised values go to layers["lognorm"] (fixes dotplots drawn from raw counts)
#   - no full-object copy for the unintegrated UMAP (memory on >1M cells)
#   - the Harmony neighbour graph is kept in obsp so part 3 can cluster without recomputing it
#   - only QC-passed cells are present, so no NaN backfilling is needed

def keep_author_embeddings(adata):
    """Rename author-provided X_pca / X_umap to X_pca_author / X_umap_author before ours overwrite them."""
    for key in ["X_pca", "X_umap"]:
        if key in adata.obsm:
            new = key + "_author"
            adata.obsm[new] = adata.obsm.pop(key)
            log.info(f"[keep_author_embeddings] Author embedding {key} kept as {new}")
    if not any(k.endswith("_author") for k in adata.obsm):
        log.info("[keep_author_embeddings] No author PCA/UMAP found")
    return adata


def _groups(n, key):
    """'10 batches', '142 patients', '6 samples': count + plural of the grouping column."""
    return f"{n} " + ("batches" if key == "batch" else key + "s")


def check_batch(adata, batch_key):
    """Batch column must exist with no missing values. Returns the number of batches."""
    if batch_key not in adata.obs.columns:
        raise KeyError(f"[check_batch] obs has no column '{batch_key}'")
    vals = adata.obs[batch_key].astype(str).str.strip().str.lower()
    n_missing = int(vals.isin(MISSING_VALUES).sum())
    if n_missing:
        raise ValueError(f"[check_batch] {n_missing:,} cells have a missing '{batch_key}'")
    counts = adata.obs[batch_key].value_counts()
    log.info(f"[check_batch] {_groups(len(counts), batch_key)} in '{batch_key}' "
             f"(cells per group: min {counts.min():,}, median {int(counts.median()):,}, max {counts.max():,})")
    return len(counts)


def normalise_log(adata, target_sum=1e4, layer="lognorm"):
    """normalize_total(target_sum) + log1p into adata.layers[layer]; X keeps raw counts."""
    X = sc.pp.normalize_total(adata, target_sum=target_sum, inplace=False)["X"]
    X = X.log1p() if sp.issparse(X) else np.log1p(X)
    adata.layers[layer] = X
    log.info(f"[normalise_log] normalize_total({target_sum:g}) + log1p -> layers['{layer}']")
    return adata


def hvg_pca(adata, n_top_genes=2000, n_pcs=50, layer="lognorm", hvg_batch_key=None, seed=0):
    """HVGs on the log-normalised layer, then PCA (no scaling) on those genes -> obsm['X_pca'].
    Defaults match the original (seurat flavour, 2,000 genes, 50 PCs). hvg_batch_key=None
    as in the original; set it to select HVGs per batch."""
    sc.pp.highly_variable_genes(adata, layer=layer, n_top_genes=n_top_genes,
                                batch_key=hvg_batch_key)
    hvg = adata.var["highly_variable"].values
    sub = sc.AnnData(adata.layers[layer][:, hvg])
    sc.pp.pca(sub, n_comps=n_pcs, random_state=seed)
    adata.obsm["X_pca"] = sub.obsm["X_pca"]
    adata.uns["pca"] = sub.uns["pca"]
    loadings = np.zeros((adata.n_vars, n_pcs))
    loadings[hvg] = sub.varm["PCs"]
    adata.varm["PCs"] = loadings
    var_ratio = sub.uns["pca"]["variance_ratio"]
    log.info(f"[hvg_pca] {int(hvg.sum()):,} HVGs -> {n_pcs} PCs "
             f"(variance explained: PC1 {var_ratio[0]:.1%}, all {var_ratio.sum():.1%})")
    return adata


def run_umap(adata, use_rep, umap_key, neighbors_key=None, n_neighbors=15, seed=42, keep_graph=True):
    """Neighbours on use_rep, then UMAP stored in obsm[umap_key].
    neighbors_key=None stores the graph under the default key (used by later clustering)."""
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=n_neighbors, random_state=seed,
                    key_added=neighbors_key)
    stash = adata.obsm.pop("X_umap", None) if umap_key != "X_umap" else None   # sc.tl.umap always writes X_umap
    sc.tl.umap(adata, random_state=seed, neighbors_key=neighbors_key or "neighbors")
    adata.obsm[umap_key] = adata.obsm.pop("X_umap")
    if stash is not None:
        adata.obsm["X_umap"] = stash
    if not keep_graph:
        k = neighbors_key or "neighbors"
        p = "" if neighbors_key is None else neighbors_key + "_"
        for key in [p + "connectivities", p + "distances"]:
            adata.obsp.pop(key, None)
        adata.uns.pop(k, None)
    log.info(f"[run_umap] {use_rep} -> neighbours (k={n_neighbors}) -> obsm['{umap_key}']"
             + ("" if keep_graph else " (graph discarded)"))
    return adata


def run_harmony(adata, batch_key, use_rep="X_pca", key_added="X_pca_harmony", seed=0):
    """harmonypy on obsm[use_rep] by batch_key -> obsm[key_added] (cells x PCs)."""
    import time
    import harmonypy as hm
    n_b = adata.obs[batch_key].nunique()
    log.info(f"[run_harmony] Start: {adata.obsm[use_rep].shape[1]} PCs x {adata.n_obs:,} cells, '{batch_key}' ({n_b} groups)")
    # harmonypy logs its parameters and every iteration through its own handler; keep only the outcome
    hlog = logging.getLogger("harmonypy")
    msgs = []
    class _Keep(logging.Handler):
        def emit(self, record):
            msgs.append(record.getMessage())
    saved = (hlog.handlers[:], hlog.propagate)
    hlog.handlers, hlog.propagate = [_Keep()], False
    t0 = time.time()
    try:
        ho = hm.run_harmony(adata.obsm[use_rep], adata.obs, batch_key, random_state=seed)
    finally:
        hlog.handlers, hlog.propagate = saved
    outcome = next((m for m in msgs if m.startswith(("Converged", "Stopped"))), "finished")
    log.info(f"[run_harmony] {outcome}")
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != adata.n_obs:          # older harmonypy returns PCs x cells
        Z = Z.T
    adata.obsm[key_added] = Z
    log.info(f"[run_harmony] Done in {(time.time() - t0) / 60:.1f} min: obsm['{use_rep}'] corrected by '{batch_key}' -> obsm['{key_added}']")
    return adata


def embedHarmony(adata, batch_key="batch", n_top_genes=2000, n_pcs=50, n_neighbors=15,
                 hvg_batch_key=None, keep_lognorm=True):
    """Part 2 in one call. Produces:
        layers['lognorm']   log-normalised values (dropped if keep_lognorm=False)
        obsm['X_pca'], obsm['X_umap']                  unintegrated
        obsm['X_pca_harmony'], obsm['X_umap_harmony']  Harmony-integrated
        obsm['X_pca_author'], obsm['X_umap_author']    if the authors provided them
        obsp connectivities/distances                  Harmony kNN graph, for clustering in part 3
    With a single batch, Harmony is skipped and the harmony keys hold the unintegrated embeddings."""
    log_summary(adata, "[embedHarmony] Input")
    adata = keep_author_embeddings(adata)
    n_batches = check_batch(adata, batch_key)
    adata = normalise_log(adata)
    adata = hvg_pca(adata, n_top_genes=n_top_genes, n_pcs=n_pcs, hvg_batch_key=hvg_batch_key)

    adata = run_umap(adata, "X_pca", "X_umap", neighbors_key="unintegrated",
                     n_neighbors=n_neighbors, keep_graph=False)
    if n_batches > 1:
        adata = run_harmony(adata, batch_key)
    else:
        log.info("[embedHarmony] WARNING: only 1 batch; Harmony skipped, X_pca_harmony = X_pca")
        adata.obsm["X_pca_harmony"] = adata.obsm["X_pca"].copy()
    adata = run_umap(adata, "X_pca_harmony", "X_umap_harmony", n_neighbors=n_neighbors)

    adata.uns["cellPipe_embed"] = {"batch_key": batch_key, "n_batches": n_batches,
                                   "n_top_genes": n_top_genes, "n_pcs": n_pcs,
                                   "n_neighbors": n_neighbors, "harmony": n_batches > 1,
                                   "version": pipeline_version()}
    if not keep_lognorm:
        del adata.layers["lognorm"]
        log.info("[embedHarmony] layers['lognorm'] dropped (keep_lognorm=False)")
    return adata


MAX_PATIENTS_PLOT = 30   # above this, patient is not plotted (UMAP grids drop the panel; integration plot uses batch)


def _plot_key(adata, col, max_patients=MAX_PATIENTS_PLOT, fallback="batch"):
    """Column to colour by: 'patient' with more than max_patients values is replaced by `fallback`."""
    if col == "patient" and adata.obs[col].nunique() > max_patients and fallback in adata.obs:
        return fallback
    return col


def _legend_ncol(col, n):
    """Patient legends use up to 2 columns; every other legend 1."""
    return 2 if col == "patient" and n > 15 else 1


def plot_integration(adata, png_path, clusterKey, batchKey="batch"):
    """Integration check after clustering, one row: unintegrated UMAP by batch | Harmony UMAP by
    batch | Harmony UMAP by cluster (labels on the clusters). Title gives the number of batches."""
    n_batch = adata.obs[batchKey].nunique()
    colKey = _plot_key(adata, batchKey)                 # >30 patients: colour by batch instead
    n_col = adata.obs[colKey].nunique()
    if colKey != batchKey:
        log.info(f"[plot_integration] {n_batch} {batchKey}s > {MAX_PATIENTS_PLOT}: coloured by {colKey} instead")
    plot = adata.copy() if any(not isinstance(adata.obs[c].dtype, pd.CategoricalDtype) for c in [colKey, clusterKey]) else adata
    for c in [colKey, clusterKey]:
        plot.obs[c] = plot.obs[c].astype(str).astype("category")
    size = max(3, 120000 / plot.n_obs)
    panels = [("X_umap", colKey, f"Unintegrated: {colKey} ({n_col})", "right margin"),
              ("X_umap_harmony", colKey, f"Integrated (Harmony on {batchKey}): {colKey}", "right margin"),
              ("X_umap_harmony", clusterKey, f"Integrated: {clusterKey} ({plot.obs[clusterKey].nunique()} clusters)", "on data")]
    fig, axes = plt.subplots(1, 3, figsize=(36, 10))
    for ax, (basis, c, title, legend) in zip(axes, panels):
        sc.pl.embedding(plot, basis=basis, color=c, ax=ax, show=False, frameon=False, size=size,
                        legend_loc=legend, legend_fontsize=9, title=title)
        h, l = ax.get_legend_handles_labels()
        if legend == "right margin" and h:
            ax.legend(h, l, ncol=_legend_ncol(c, len(l)), loc="center left", bbox_to_anchor=(1.0, 0.5),
                      fontsize=9, frameon=False, markerscale=2)
    fig.suptitle(f"Integration: Harmony on '{batchKey}' ({_groups(n_batch, batchKey)}) | {plot.n_obs:,} cells", fontsize=20, y=1.03)
    plt.tight_layout()
    plt.savefig(png_path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    log.info(f"[plot_integration] Saved {png_path}")


def plot_embeddings(adata, png_path, colors=None, point_size=None):
    """Integration check: rows = unintegrated / Harmony UMAP, columns = obs columns in `colors`.
    Default colors: batch, then celltype.author if present, then the first of
    ethnicity / timepoint / sex with more than one value."""
    if colors is None:
        colors = ["batch"]
        if "celltype.author" in adata.obs.columns and adata.obs["celltype.author"].nunique() > 1:
            colors.append("celltype.author")
        for c in ["ethnicity", "timepoint", "sex"]:
            if c in adata.obs.columns and adata.obs[c].nunique() > 1:
                colors.append(c)
                break
    colors = [c for c in colors if c in adata.obs.columns]
    bases = [("X_umap", "Unintegrated"), ("X_umap_harmony", "Harmony")]
    plot = adata.copy() if any(not isinstance(adata.obs[c].dtype, pd.CategoricalDtype) for c in colors) else adata
    for c in colors:
        if not isinstance(plot.obs[c].dtype, pd.CategoricalDtype):
            plot.obs[c] = plot.obs[c].astype(str).astype("category")
    size = point_size or max(0.5, 120000 / max(plot.n_obs, 1))
    fig, axes = plt.subplots(len(bases), len(colors), figsize=(9 * len(colors), 8 * len(bases)), squeeze=False)
    for i, (basis, label) in enumerate(bases):
        for j, c in enumerate(colors):
            ax = axes[i, j]
            many = plot.obs[c].nunique() > 40
            sc.pl.embedding(plot, basis=basis, color=c, ax=ax, show=False, size=size,
                            legend_loc="none" if many else "right margin", frameon=False)
            ax.set_title(f"{label}: {c}" + (" (legend hidden, >40 groups)" if many else ""))
    fig.suptitle(f"n cells: {plot.n_obs:,}", fontsize=16)
    plt.tight_layout()
    plt.savefig(png_path, dpi=150, bbox_inches="tight")
    plt.close()
    log.info(f"[plot_embeddings] Saved {png_path}")


# ==================================================== PART 3: annotation (xxx.annot.py) ==================================================== #
# PBMC marker panel: read from markers/pbmcMarkers.csv next to this file (one source for the dotplots, the
# claude.geneexp.csv panel columns and the annotation vocabulary). Grouped by L1, in file order.
MARKERS_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "markers", "pbmcMarkers.csv")


def marker_path(name=None):
    """Marker CSV path: None = pbmcMarkers.csv; a bare file name is looked up in the pipeline's markers/ folder."""
    if name is None:
        return MARKERS_CSV
    return name if os.path.isfile(name) else os.path.join(os.path.dirname(MARKERS_CSV), name)


def load_markers(path=None):
    """{L1: [genes]} from a marker CSV (see marker_path): positive rows (Dir = pos), groups and genes in file order,
    each gene once per group (a gene may appear in several groups). Includes the Type = qc rows (L1 = Other).
    Negative rows (Dir = neg) are annotation rules, not panel genes."""
    m = pd.read_csv(marker_path(path))
    m = m[m["Dir"].astype(str).str.lower() == "pos"]
    return {l1: list(dict.fromkeys(g["Gene"])) for l1, g in m.groupby("L1", sort=False)}

# Columns of the annotation file returned by the Claude step (one row per cluster).
CLAUDE_COLUMNS = ["cluster", "celltype", "L1", "confidence", "flag", "evidence"]
CLAUDE_FLAGS = {"", "none", "lowqual", "recluster"}
DISCARD_LABELS = {"lowqual", "doublet"}


def _marker_list(adata, markers=None):
    """Flatten a marker dict/list, drop duplicates and genes absent from var (logged)."""
    markers = load_markers() if markers is None else markers
    flat = [g for v in (markers.values() if isinstance(markers, dict) else [markers]) for g in v]
    flat = list(dict.fromkeys(flat))
    present = [g for g in flat if g in adata.var_names]
    dropped = [g for g in flat if g not in adata.var_names]
    if dropped:
        log.info(f"[markers] {len(dropped)} panel genes not in data: {dropped}")
    return present


def _add_centroid_labels(ax, coords, labels, fontsize=10):
    for lab in pd.unique(labels):
        m = (labels == lab)
        ax.text(coords[m, 0].mean(), coords[m, 1].mean(), str(lab), fontsize=fontsize,
                fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.6, ec="none"))


def _embedding_panel(ax, adata, basis, color, title, labels_on=True):
    obs_col = adata.obs[color]
    if not isinstance(obs_col.dtype, pd.CategoricalDtype):
        adata.obs[color] = obs_col.astype(str).astype("category")
    many = adata.obs[color].nunique() > 40
    sc.pl.embedding(adata, basis=basis, color=color, ax=ax, show=False, frameon=False,
                    size=max(0.5, 120000 / max(adata.n_obs, 1)), sort_order=False,
                    legend_loc="none" if many else "right margin")
    if labels_on:
        _add_centroid_labels(ax, adata.obsm[basis], adata.obs[color].astype(str).values)
    ax.set_title(title)


def umapHarmony(adata, batchKey="batch", nPCs=50, pltUMAP=None, nHVG=2000, keep_lognorm=True):
    """Step 5: normalise (1e4) + log1p -> HVG -> PCA (no scaling) -> unintegrated UMAP and
    Harmony on batchKey -> integrated UMAP. Always integrates (one batch: Harmony skipped with a warning).
    Author X_pca / X_umap are kept as X_pca_author / X_umap_author.
    X keeps raw counts; log-normalised values in layers['lognorm'].
    pltUMAP: unintegrated vs Harmony UMAP coloured by batch / author cell type / metadata."""
    adata = embedHarmony(adata, batch_key=batchKey, n_top_genes=nHVG, n_pcs=nPCs, keep_lognorm=keep_lognorm)
    if pltUMAP:
        plot_embeddings(adata, pltUMAP, colors=[c for c in [batchKey, "celltype.author"] if c in adata.obs.columns])
    return adata


def _cluster_means(adata, key, genes, layer="lognorm"):
    """Mean expression and fraction expressing per cluster for `genes` (sparse-friendly)."""
    X = adata.layers[layer][:, [adata.var_names.get_loc(g) for g in genes]]
    X = sp.csr_matrix(X)
    groups = adata.obs[key].astype(str)
    cats = pd.Index(pd.unique(groups))
    codes = cats.get_indexer(groups)
    M = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(cats), len(codes)))
    n = np.asarray(M.sum(axis=1)).ravel()[:, None]
    mean = np.asarray((M @ X).todense()) / n
    pct = np.asarray((M @ (X > 0).astype(np.float32)).todense()) / n * 100
    return (pd.DataFrame(mean, index=cats, columns=genes), pd.DataFrame(pct, index=cats, columns=genes))


def clustNmarkers(adata, res=3, pltUMAP=None, pltDotplot=None, csvMarkers=None, csvAgent=None,
                  markers=None, n_top=30, max_cells_per_cluster=1000, n_nearest=3, seed=42):
    """Step 6: Leiden clustering on the Harmony graph, marker genes, and the tables for the
    Claude annotation step. Cluster column: f"clustR{res:g}" (res=3 -> clustR3, as in the original).
      pltUMAP    Harmony UMAP coloured by cluster (labels at centroids) and author cell type
      pltDotplot canonical PBMC marker panel by cluster (log-normalised values)
      csvMarkers top `n_top` markers per cluster (Wilcoxon on log-normalised values, up to
                 `max_cells_per_cluster` cells sampled per cluster)
      csvAgent   one row per cluster: size, donors, QC medians, Harmony-UMAP centroid, nearest
                 clusters in Harmony PCA space, author-label majority, top markers, and mean
                 expression + % expressing for each panel gene."""
    key = f"clustR{res:g}"
    if "connectivities" not in adata.obsp:
        log.info("[clustNmarkers] No neighbour graph found; computing it on X_pca_harmony")
        sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=seed)
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2, directed=False, resolution=res,
                 key_added=key, random_state=seed)
    n_cl = adata.obs[key].nunique()
    log.info(f"[clustNmarkers] Leiden res={res} -> {n_cl} clusters in obs['{key}']")

    # markers on a per-cluster subsample (Wilcoxon on >1M cells is slow and gains nothing)
    rng = np.random.default_rng(seed)
    idx = np.concatenate([rng.choice(np.where(adata.obs[key].values == c)[0],
                                     size=min(max_cells_per_cluster, int((adata.obs[key] == c).sum())),
                                     replace=False)
                          for c in adata.obs[key].cat.categories])
    sub = sc.AnnData(adata.layers["lognorm"][np.sort(idx)], obs=adata.obs.iloc[np.sort(idx)][[key]].copy(),
                     var=pd.DataFrame(index=adata.var_names))
    sc.tl.rank_genes_groups(sub, key, method="wilcoxon", pts=True)
    mk = sc.get.rank_genes_groups_df(sub, group=None)
    mk = mk.sort_values(["group", "scores"], ascending=[True, False]).groupby("group", observed=True).head(n_top)
    mk = mk.rename(columns={"group": key, "names": "gene", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})
    if csvMarkers:
        mk.to_csv(csvMarkers, index=False)
        log.info(f"[clustNmarkers] Top {n_top} markers per cluster -> {csvMarkers}")

    panel = _marker_list(adata, markers)
    if csvAgent:
        obs = adata.obs
        g = obs.groupby(key, observed=True)
        tab = pd.DataFrame({"n_cells": g.size()})
        tab["pct_cells"] = (tab["n_cells"] / adata.n_obs * 100).round(2)
        if "patient" in obs.columns:
            tab["n_patients"] = g["patient"].nunique()
            tab["top_patient_frac"] = g["patient"].agg(lambda s: s.value_counts(normalize=True).iloc[0]).round(3)
        for m in ["nGene", "nCount", "pctMT"]:
            if m in obs.columns:
                tab[f"median_{m}"] = g[m].median().round(2)
        um = pd.DataFrame(adata.obsm["X_umap_harmony"][:, :2], index=obs.index, columns=["umap_x", "umap_y"])
        tab[["umap_x", "umap_y"]] = um.groupby(obs[key], observed=True).mean().round(3)
        pcs = pd.DataFrame(adata.obsm["X_pca_harmony"], index=obs.index).groupby(obs[key], observed=True).mean()
        d = np.linalg.norm(pcs.values[:, None, :] - pcs.values[None, :, :], axis=2)
        np.fill_diagonal(d, np.inf)
        tab["nearest_clusters"] = [";".join(pcs.index[np.argsort(row)[:n_nearest]].astype(str)) for row in d]
        if "celltype.author" in obs.columns and obs["celltype.author"].nunique() > 1:
            tab["author_label"] = g["celltype.author"].agg(lambda s: s.value_counts().index[0])
            tab["author_label_frac"] = g["celltype.author"].agg(lambda s: s.value_counts(normalize=True).iloc[0]).round(3)
        tab["top_markers"] = mk.groupby(key, observed=True)["gene"].agg(lambda s: ";".join(s.head(10)))
        mean, pct = _cluster_means(adata, key, panel)
        tab = tab.join(mean.round(3).add_suffix("_mean")).join(pct.round(1).add_suffix("_pct"))
        tab.index.name = key
        tab.to_csv(csvAgent)
        log.info(f"[clustNmarkers] Agent table ({len(tab)} clusters x {tab.shape[1]} columns) -> {csvAgent}")

    if pltUMAP:
        cols = [key] + (["celltype.author"] if "celltype.author" in adata.obs.columns
                        and adata.obs["celltype.author"].nunique() > 1 else [])
        fig, axes = plt.subplots(1, len(cols), figsize=(14 * len(cols), 12), squeeze=False)
        for ax, c in zip(axes[0], cols):
            _embedding_panel(ax, adata, "X_umap_harmony", c, f"Harmony UMAP: {c}", labels_on=(c == key))
        plt.tight_layout()
        plt.savefig(pltUMAP, dpi=120, bbox_inches="tight")
        plt.close(fig)
        log.info(f"[clustNmarkers] Saved {pltUMAP}")
    if pltDotplot:
        sc.tl.dendrogram(adata, groupby=key, use_rep="X_pca_harmony")
        dp = sc.pl.dotplot(adata, panel, groupby=key, layer="lognorm", standard_scale="var",
                           dendrogram=True, show=False, return_fig=True)
        dp.savefig(pltDotplot, dpi=120, bbox_inches="tight")
        plt.close("all")
        log.info(f"[clustNmarkers] Saved {pltDotplot}")
    return adata


def _natural_key(label):
    """'12.3' -> (12, 3), '7' -> (7,) so cluster labels sort numerically."""
    return tuple(int(p) if p.isdigit() else p for p in str(label).split("."))


def _rank_markers(adata, key, labels, cells, n_top, layer="lognorm"):
    """Wilcoxon markers of each label vs all other labels among `cells` (row indices); top n_top per group."""
    m = sc.AnnData(adata.layers[layer][cells], obs=pd.DataFrame({key: labels[cells]}, index=adata.obs_names[cells]),
                   var=pd.DataFrame(index=adata.var_names))
    sc.tl.rank_genes_groups(m, key, method="wilcoxon", pts=True)
    df = sc.get.rank_genes_groups_df(m, group=None)
    df = df.sort_values(["group", "scores"], ascending=[True, False]).groupby("group", observed=True).head(n_top)
    return df.rename(columns={"group": key, "names": "gene", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})


def subclustNmarkers(adata, clusterKey, subclusters, key_added=None, pltDotplot=None, csvMarkers=None,
                     csvAgent=None, markers=None, n_neighbors=15, n_top=30, max_cells_per_cluster=1000, seed=42,
                     merge=False, res_all=0.8, min_cells=100, min_frac=0.01, global_cells_per_cluster=300):
    """Step 6b: Leiden subclustering, to split mixed clusters (e.g. MAIT inside CD8 GZMK+).
    subclusters: {parent cluster: Leiden resolution}, "all" (every cluster at res_all), or {"all": res, "6": 1.2, ...}
    (every cluster at res, with per-cluster overrides). Each parent is re-clustered independently (own cells, fixed
    seed), so changing one parent's resolution leaves the other subclusters unchanged. Each parent is re-clustered
    on its own cells (new kNN graph on the global Harmony PCs). Subclusters smaller than max(min_cells, min_frac x
    parent size) are folded into the nearest sibling (Harmony PC centroids); a parent left with one subcluster keeps
    its label. Labels '<parent>.<n>' (n = 0 for the largest) go to obs[key_added] (default clusterKey + 'sub').
      csvMarkers  top `n_top` markers per subcluster vs its sibling subclusters (reference = "sibling subclusters")
      csvAgent    one row per subcluster: parent, size, share of parent, donors, QC medians, top markers, and mean
                  expression + % expressing for each panel gene
      pltDotplot  marker panel by subcluster
    merge=True: csvMarkers / csvAgent are (re)written at key_added level from adata alone: one row per cluster to
      annotate (subclusters replace their parent), markers vs ALL other clusters of the whole dataset for every cluster
      (reference = "all clusters", up to global_cells_per_cluster cells each) plus the sibling markers. Nothing is
      re-clustered at clusterKey level, so it can be rerun on a saved object with new resolutions."""
    key = key_added or clusterKey + "sub"
    parent_lab = adata.obs[clusterKey].astype(str)
    if isinstance(subclusters, str):
        if subclusters != "all":
            raise ValueError("[subclustNmarkers] subclusters must be a dict or 'all'")
        subclusters = {"all": res_all}
    subclusters = {str(k): v for k, v in subclusters.items()}
    if "all" in subclusters:   # {"all": 0.8, "6": 1.2}: every cluster at 0.8, cluster 6 at 1.2
        base = subclusters.pop("all")
        subclusters = {c: subclusters.get(c, base) for c in sorted(parent_lab.unique(), key=_natural_key)}
    lab = parent_lab.copy()
    rng = np.random.default_rng(seed)
    pcs = np.asarray(adata.obsm["X_pca_harmony"])
    mks, split, n_folded = [], [], 0
    for parent, res in subclusters.items():
        parent = str(parent)
        idx = np.where(parent_lab.values == parent)[0]
        if len(idx) == 0:
            raise ValueError(f"[subclustNmarkers] cluster '{parent}' not found in obs['{clusterKey}']")
        if len(idx) < 2 * min_cells:
            continue                                   # too small to give two subclusters of min_cells
        sub = sc.AnnData(np.zeros((len(idx), 1), dtype=np.float32), obs=pd.DataFrame(index=adata.obs_names[idx]))
        sub.obsm["X_pca_harmony"] = pcs[idx]
        sc.pp.neighbors(sub, use_rep="X_pca_harmony", n_neighbors=min(n_neighbors, len(idx) - 1), random_state=seed)
        sc.tl.leiden(sub, flavor="igraph", n_iterations=2, directed=False, resolution=res, random_state=seed)
        raw = sub.obs["leiden"].astype(str).values
        sizes = pd.Series(raw).value_counts()
        big = sizes[sizes >= max(min_cells, min_frac * len(idx))].index.tolist()
        if len(big) < 2:
            continue                                   # nothing worth splitting: parent keeps its label
        cent = {b: pcs[idx][raw == b].mean(axis=0) for b in big}
        for s_ in sizes.index.difference(big):         # fold small subclusters into the nearest big sibling
            c = pcs[idx][raw == s_].mean(axis=0)
            raw[raw == s_] = min(big, key=lambda b: np.linalg.norm(cent[b] - c))
            n_folded += 1
        order = pd.Series(raw).value_counts().index    # renumber: .0 = largest
        sublab = np.array([f"{parent}.{list(order).index(r)}" for r in raw])
        lab.iloc[idx] = sublab
        split.append(f"{parent}->{len(order)}")
        pick = np.sort(np.concatenate([rng.choice(idx[sublab == s_], size=min(max_cells_per_cluster, int((sublab == s_).sum())),
                                                  replace=False) for s_ in sorted(set(sublab), key=_natural_key)]))
        mks.append(_rank_markers(adata, key, lab.values, pick, n_top))
    cats = sorted(lab.unique(), key=_natural_key)
    adata.obs[key] = pd.Categorical(lab.values, categories=cats)
    adata.uns["subcluster"] = {"clusterKey": clusterKey, "key": key, "resolutions": {str(k): float(v) for k, v in subclusters.items()}}
    log.info(f"[subclustNmarkers] {len(subclusters)} clusters tried, {len(split)} split ({', '.join(split) or 'none'}), "
             f"{n_folded} small subclusters folded: {parent_lab.nunique()} clusters -> {len(cats)} in obs['{key}']")

    parents = {p.split("->")[0] for p in split}
    mk_sib = (pd.concat(mks) if mks else pd.DataFrame(columns=[key, "gene"])).assign(reference="sibling subclusters")
    mk_all = None
    if merge:   # markers of every cluster vs all other clusters in the whole dataset
        labs = lab.values
        pick = np.sort(np.concatenate([rng.choice(np.where(labs == c)[0], size=min(global_cells_per_cluster, int((labs == c).sum())),
                                                  replace=False) for c in cats]))
        mk_all = _rank_markers(adata, key, labs, pick, n_top).assign(reference="all clusters")
    if csvMarkers:
        mk = pd.concat([mk_all, mk_sib], ignore_index=True) if merge else mk_sib
        mk[key] = mk[key].astype(str)
        mk = mk.iloc[sorted(range(len(mk)), key=lambda i: (_natural_key(mk[key].iat[i]), mk["reference"].iat[i] != "all clusters", i))]
        mk.to_csv(csvMarkers, index=False)
        log.info(f"[subclustNmarkers] Markers {'(vs whole dataset + vs siblings) merged into' if merge else '(vs siblings) ->'} {csvMarkers}")
    is_sub = lab.str.contains(r"\.").values
    panel = _marker_list(adata, markers)
    top10 = lambda df: df.groupby(key, observed=True)["gene"].agg(lambda x: ";".join(x.head(10))) if df is not None and len(df) else None
    if csvAgent and (merge or is_sub.any()):
        # merge=True: built from adata for every cluster to annotate (no old CSV is read), so repeated
        # subclustering passes on the same clustering always give the same table
        s = adata if merge else adata[is_sub]
        obs = s.obs
        g = obs.groupby(key, observed=True)
        tab = pd.DataFrame({"n_cells": g.size()})
        tab.insert(0, "parent", [str(c).split(".")[0] for c in tab.index])
        parent_n = obs[clusterKey].astype(str).value_counts()
        tab["pct_of_parent"] = [round(n / parent_n[p] * 100, 1) for p, n in zip(tab["parent"], tab["n_cells"])]
        tab["pct_cells"] = (tab["n_cells"] / adata.n_obs * 100).round(2)
        if "patient" in obs.columns:
            tab["n_patients"] = g["patient"].nunique()
            tab["top_patient_frac"] = g["patient"].agg(lambda x: x.value_counts(normalize=True).iloc[0]).round(3)
        for q in ["nGene", "nCount", "pctMT"]:
            if q in obs.columns:
                tab[f"median_{q}"] = g[q].median().round(2)
        if "X_umap_harmony" in s.obsm:
            um = pd.DataFrame(np.asarray(s.obsm["X_umap_harmony"])[:, :2], index=obs.index, columns=["umap_x", "umap_y"])
            tab[["umap_x", "umap_y"]] = um.groupby(obs[key], observed=True).mean().round(3)
        if "X_pca_harmony" in s.obsm:   # 3 closest clusters by Harmony PCA centroid (more faithful than UMAP distance)
            pcs = pd.DataFrame(np.asarray(s.obsm["X_pca_harmony"]), index=obs.index).groupby(obs[key], observed=True).mean()
            dist = np.linalg.norm(pcs.values[:, None, :] - pcs.values[None, :, :], axis=2)
            np.fill_diagonal(dist, np.inf)
            near = pd.Series([";".join(pcs.index[np.argsort(r)[:3]].astype(str)) for r in dist], index=pcs.index.astype(str))
            tab["nearest_clusters"] = near.reindex(tab.index.astype(str)).values
        if merge:
            tab["top_markers"] = top10(mk_all)
        tab["top_markers_vs_siblings"] = top10(mk_sib)
        mean, pct = _cluster_means(s, key, panel)
        tab = tab.join(mean.round(3).add_suffix("_mean")).join(pct.round(1).add_suffix("_pct"))
        tab = tab.loc[sorted(tab.index, key=_natural_key)]
        tab.index.name = key
        tab.to_csv(csvAgent)
        log.info(f"[subclustNmarkers] Agent table ({len(tab)} rows) -> {csvAgent}")
    if pltDotplot and is_sub.any():
        s = adata[is_sub].copy()
        s.obs[key] = s.obs[key].cat.remove_unused_categories()
        dp = sc.pl.dotplot(s, panel, groupby=key, layer="lognorm", standard_scale="var", show=False, return_fig=True)
        dp.savefig(pltDotplot, dpi=120, bbox_inches="tight")
        plt.close("all")
        log.info(f"[subclustNmarkers] Saved {pltDotplot}")
    return adata


def write_claude_template(adata, path, clusterKey="clustR3"):
    """Empty annotation file for the Claude step: one row per cluster, columns CLAUDE_COLUMNS.
    celltype = harmonised L2 label; L1 optional (else taken from the L2 prefix before '_');
    confidence = high / medium / low; flag = none / lowQual / recluster; evidence = one line."""
    clusters = sorted(adata.obs[clusterKey].astype(str).unique(), key=lambda x: (len(x), x))
    pd.DataFrame({"cluster": clusters, "celltype": "", "L1": "", "confidence": "",
                  "flag": "", "evidence": ""}).to_csv(path, index=False)
    log.info(f"[write_claude_template] {len(clusters)} clusters -> {path}")


def annotateClust(adata, oupCLAUDE, clusterKey="clustR3", allowedLabels=None, discardLabels=DISCARD_LABELS):
    """Step 7: apply the Claude cluster annotation (keeps all cells).
    oupCLAUDE: CSV with CLAUDE_COLUMNS (only cluster and celltype are required).
    Adds obs annotL2 (celltype), annotL1 (L1 column, else L2 prefix before '_'), annotConf, annotFlag,
    and qc_std (True = passes QC; False = labelled lowQual/doublet or flagged lowQual).
    Stops with an error if a cluster is missing from the file, a label is outside allowedLabels,
    or a cluster is flagged 'recluster'. Remove the qc_std False cells with removeLowQual."""
    ann = pd.read_csv(oupCLAUDE, dtype=str).fillna("")
    ann.columns = [c.strip() for c in ann.columns]
    if clusterKey in ann.columns and "cluster" not in ann.columns:
        ann = ann.rename(columns={clusterKey: "cluster"})
    for col in ["cluster", "celltype"]:
        if col not in ann.columns:
            raise KeyError(f"[annotateClust] {oupCLAUDE} has no '{col}' column")
    for col in ["L1", "confidence", "flag", "evidence"]:
        if col not in ann.columns:
            ann[col] = ""
    ann = ann.apply(lambda s: s.str.strip())
    ann["flag"] = ann["flag"].str.lower()

    clusters = set(adata.obs[clusterKey].astype(str))
    missing = sorted(clusters - set(ann["cluster"]))
    blank = sorted(ann.loc[ann["celltype"] == "", "cluster"])
    if missing or blank:
        raise ValueError(f"[annotateClust] Clusters without a cell type: missing {missing}, blank {blank}")
    extra = sorted(set(ann["cluster"]) - clusters)
    if extra:
        log.info(f"[annotateClust] WARNING: clusters in the file but not in the data (ignored): {extra}")
    bad_flags = sorted(set(ann["flag"]) - CLAUDE_FLAGS)
    if bad_flags:
        raise ValueError(f"[annotateClust] Unknown flag values {bad_flags}; use none / lowQual / recluster")
    recl = sorted(ann.loc[ann["flag"] == "recluster", "cluster"])
    if recl:
        raise ValueError(f"[annotateClust] Clusters flagged 'recluster': {recl}. Subclustering is not "
                         "implemented yet; relabel them or remove the flag to continue.")
    if allowedLabels is not None:
        ok = set(allowedLabels) | {l for l in ann["celltype"] if l.lower() in discardLabels}
        bad = sorted(set(ann["celltype"]) - ok)
        if bad:
            raise ValueError(f"[annotateClust] Labels not in the harmonised vocabulary: {bad}")

    ann = ann.set_index("cluster")
    cl = adata.obs[clusterKey].astype(str)
    adata.obs["annotL2"] = cl.map(ann["celltype"]).values
    l1 = cl.map(ann["L1"])
    adata.obs["annotL1"] = np.where(l1 != "", l1, adata.obs["annotL2"].str.split("_").str[0])
    adata.obs["annotConf"] = cl.map(ann["confidence"]).values
    adata.obs["annotFlag"] = cl.map(ann["flag"]).replace("", "none").values
    for c in ["annotL2", "annotL1", "annotConf", "annotFlag"]:
        adata.obs[c] = adata.obs[c].astype(str).astype("category")
    counts = adata.obs["annotL2"].value_counts()
    log.info(f"[annotateClust] {ann.shape[0]} clusters -> {counts.size} cell types:\n{counts.to_string()}")

    is_low = adata.obs["annotL2"].str.lower().isin(discardLabels) | (adata.obs["annotFlag"] == "lowqual")
    adata.obs["qc_std"] = ~is_low.values
    n_low = int(is_low.sum())
    log.info(f"[annotateClust] qc_std: {adata.n_obs - n_low:,} cells pass, {n_low:,} low-quality/doublet")
    return adata


REMOVED_COLS = ["annotL2", "annotL1", "batch", "patient", "disease", "subtype", "sample"]


def removeLowQual(adata):
    """Step 8: keep the qc_std True cells and drop the qc_std column (the final object).
    The removed cells' labels and UMAP positions are kept in uns['removed_cells'] (appended on reruns), so
    with_removed() can still plot figures 1/2 with every cell after RUN 2 is run again on the final object."""
    n0 = adata.n_obs
    gone = adata.obs["qc_std"].astype(str).values != "True"
    new = {"obs": adata.obs.loc[gone, [c for c in REMOVED_COLS if c in adata.obs]].astype(str)}
    for b in ["X_umap", "X_umap_harmony"]:
        if b in adata.obsm:
            new[b] = np.asarray(adata.obsm[b])[gone]
    old = adata.uns.get("removed_cells")
    if old is not None and len(old["obs"]):
        new = {k: (pd.concat([old[k], new[k]]) if k == "obs" else np.vstack([old[k], new[k]])) for k in new}
    adata = adata[~gone].copy()
    del adata.obs["qc_std"]
    adata.uns["removed_cells"] = new
    log.info(f"[removeLowQual] Removed {n0 - adata.n_obs:,} lowQual/doublet cells "
             f"({(n0 - adata.n_obs) / n0 * 100:.2f}%); {adata.n_obs:,} remain; {len(new['obs']):,} kept for figures 1/2")
    return adata


def with_removed(adata):
    """Object for figures 1/2: adata plus the cells removed by an earlier RUN 2 (uns['removed_cells']),
    with qc_std False for those. Plot-only: obs + UMAPs, no expression."""
    old = adata.uns.get("removed_cells")
    if old is None or not len(old["obs"]):
        return adata
    cols = [c for c in REMOVED_COLS if c in adata.obs and c in old["obs"]]
    o = pd.concat([adata.obs[cols].astype(str).assign(qc_std=adata.obs["qc_std"].astype(str) if "qc_std" in adata.obs else "True"),
                   old["obs"][cols].astype(str).assign(qc_std="False")])
    o.index = o.index.astype(str)
    plot = sc.AnnData(obs=o)
    for b in ["X_umap", "X_umap_harmony"]:
        if b in adata.obsm and b in old:
            plot.obsm[b] = np.vstack([np.asarray(adata.obsm[b]), np.asarray(old[b])])
    log.info(f"[with_removed] figures 1/2 include {len(old['obs']):,} cells removed by an earlier RUN 2")
    return plot


# ---------------------------------------------------- final figures ---------------------------------------------------- #
LEGENDFS, TEXTFS, TITLE_FS = 20, 20, 28      # legend, point size / centroid label, panel title (from AIDA25.raw.py)


def _centroid_labels(ax, adata, basis, groupby, fontsize=TEXTFS):
    coords, labels = adata.obsm[basis], adata.obs[groupby]
    for lab in labels.unique():
        m = (labels == lab).values
        ax.text(coords[m, 0].mean(), coords[m, 1].mean(), lab, fontsize=fontsize, fontweight="bold",
                ha="center", va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.5, ec="none"))


# Compartment colours: every L1 group has a base hue; its cell types get distinct shades of it (light -> dark).
L1_COLORS = {"LymBC": "#2171b5", "LymT4": "#238b45", "LymT8": "#cb181d", "LymTn": "#6a51a3", "LymNK": "#e6550d",
             "MyeMn": "#8c510a", "MyeDC": "#c51b7d", "Other": "#525252"}
DISCARD_COLOR = "#d9d9d9"


def annot_palette(labels, markers=None):
    """{label: hex colour} for annotation labels (annotL2 cell types or annotL1 groups), coloured by compartment (L1).
    Cell types of one L1 group get shades of its hue, spread from light to dark so they stay distinct.
    L1 comes from the marker file (markers = file name/path, default pbmcMarkers.csv), else the text before '_'.
    Returns None if any label has no known compartment (the caller keeps the default palette)."""
    m = pd.read_csv(marker_path(markers))
    l1_of = dict(zip(m["Celltype"], m["L1"]))
    labels = [str(x) for x in labels]
    group = {}
    for lab in labels:
        if lab.lower() in DISCARD_LABELS:
            continue
        l1 = lab if lab in L1_COLORS else l1_of.get(lab, next((k for k in L1_COLORS if lab.startswith(k)), lab.split("_")[0]))
        if l1 not in L1_COLORS:
            return None
        group.setdefault(l1, []).append(lab)
    pal = {lab: DISCARD_COLOR for lab in labels if lab.lower() in DISCARD_LABELS}
    for l1, labs in group.items():
        base = np.array(matplotlib.colors.to_rgb(L1_COLORS[l1]))
        labs = sorted(labs, key=_natural_key)
        n = len(labs)
        for i, lab in enumerate(labs):
            t = 0.0 if n == 1 else -0.45 + 0.8 * i / (n - 1)     # -0.45 (lighter) ... +0.35 (darker)
            rgb = base + (1 - base) * -t if t < 0 else base * (1 - t)
            pal[lab] = matplotlib.colors.to_hex(np.clip(rgb, 0, 1))
    return pal


HEALTHY_LABELS = {"healthy", "control", "controls", "hc", "normal", "nil", "none", "ctrl"}
HEALTHY_COLOR = "#bdbdbd"
ORDINAL_COLS = ("subtype", "severity", "timepoint", "who", "stage", "grade")


def _ordinal_value(cat):
    """Number for an ordered label: 'WHO-4' -> 4, 'T2' -> 2, 'Day28' -> 28; a run of consecutive digits is a range,
    'WHO-123' -> 2 and 'WHO-67' -> 6.5 (COMBAT-style). None if the label has no number."""
    import re
    nums = re.findall(r"\d+", str(cat))
    if not nums:
        return None
    d = nums[0]
    if len(d) > 1 and all(int(b) - int(a) == 1 for a, b in zip(d, d[1:])):
        return float(np.mean([int(x) for x in d]))
    return float(d)


def ordinal_palette(series, col=""):
    """{category: colour} for an ordered column (WHO score, severity, timepoint): healthy/control/NIL grey, the rest a
    light -> dark gradient (YlOrRd) by order. Order = the categorical order if the column is an ordered categorical,
    else the number in each label. None when the column does not look ordinal (then the default palette is used)."""
    cats = list(series.cat.categories) if isinstance(series.dtype, pd.CategoricalDtype) else sorted(pd.unique(series.astype(str)))
    rest = [c for c in cats if str(c).strip().lower() not in HEALTHY_LABELS]
    if isinstance(series.dtype, pd.CategoricalDtype) and series.cat.ordered:
        order = rest
    else:
        if str(col).lower() not in ORDINAL_COLS or len(rest) < 2:
            return None
        vals = {c: _ordinal_value(c) for c in rest}
        if any(v is None for v in vals.values()):
            return None
        order = sorted(rest, key=lambda c: (vals[c], str(c)))
    cmap = plt.get_cmap("YlOrRd")
    pal = {c: HEALTHY_COLOR for c in cats if c not in rest}
    for i, c in enumerate(order):
        pal[c] = matplotlib.colors.to_hex(cmap(0.3 + 0.7 * (i / max(len(order) - 1, 1))))
    return pal


def _text_color(c):
    """Readable text colour: light shades are darkened (label text is drawn on white)."""
    rgb = np.array(matplotlib.colors.to_rgb(c))
    lum = rgb @ [0.299, 0.587, 0.114]
    return matplotlib.colors.to_hex(rgb * (0.55 / lum) if lum > 0.55 else rgb)


def _repel_labels(ax, coords, labels, fontsize=TEXTFS, color_of=None):
    """Labels outside the cloud of cells (left or right, by the side of their centroid), spread so they do not
    overlap, each joined to its population's centre by a thin line (like ggrepel with segments). The centre is the
    cell closest to the population's median, so it always lies on the population."""
    coords = np.asarray(coords)[:, :2]
    labels = np.asarray(labels).astype(str)
    x0, y0 = coords.min(axis=0); x1, y1 = coords.max(axis=0)
    cx, w, h = (x0 + x1) / 2, x1 - x0, y1 - y0
    anchors = []
    for lab in pd.unique(labels):
        pts = coords[labels == lab]
        med = np.median(pts, axis=0)
        anchors.append((lab, pts[np.argmin(((pts - med) ** 2).sum(axis=1))]))
    # vertical room per label in data units (axes are ~18 in tall in plot_umaps)
    step = max(h * fontsize * 1.6 / 72 / 18, h / max(len(anchors), 1) / 2.2) if len(anchors) else 0
    pad = 0.06 * w
    for side in ["left", "right"]:
        sel = sorted([a for a in anchors if (a[1][0] < cx) == (side == "left")], key=lambda a: a[1][1])
        ys = [a[1][1] for a in sel]
        for i in range(1, len(ys)):                       # push up until labels are `step` apart
            ys[i] = max(ys[i], ys[i - 1] + step)
        if ys and ys[-1] > y1:                            # shift back down if the column runs off the top
            shift = ys[-1] - y1
            ys = [y - shift for y in ys]
            for i in range(len(ys) - 2, -1, -1):
                ys[i] = min(ys[i], ys[i + 1] - step)
        xl = x0 - pad if side == "left" else x1 + pad
        for (lab, (ax_, ay_)), ly in zip(sel, ys):
            ax.plot([ax_, xl], [ay_, ly], color="#444444", lw=1.2, zorder=4)
            ax.scatter([ax_], [ay_], s=25, color="black", zorder=5)
            ax.text(xl, ly, f" {lab} " if side == "right" else f" {lab} ", fontsize=fontsize, fontweight="bold",
                    ha="right" if side == "left" else "left", va="center", zorder=6,
                    color=_text_color((color_of or {}).get(lab, "black")))
    xr = 0.45 * w                                         # room for the label columns
    ax.set_xlim(x0 - pad - xr, x1 + pad + xr)
    ax.set_ylim(min(y0, *(a[1][1] for a in anchors)) - step, y1 + step)


def plot_umaps(adata, panels, path, title, labelled=("annotL2", "annotL1"), ncol=3):
    """Grid of large square UMAP panels, one-column legends (patient: up to 2 columns).
    panels: list of (basis, obs column, panel title); columns in `labelled` get centroid labels.
    'patient' panels are dropped when there are more than MAX_PATIENTS_PLOT patients; so are columns missing from obs."""
    n_pat = adata.obs["patient"].nunique() if "patient" in adata.obs else 0
    keep = [p for p in panels if p[1] in adata.obs and not (p[1] == "patient" and n_pat > MAX_PATIENTS_PLOT)]
    if len(keep) < len(panels):
        log.info(f"[plot_umaps] Not plotted: {sorted({p[1] for p in panels} - {p[1] for p in keep})}"
                 + (f" ({n_pat} patients > {MAX_PATIENTS_PLOT})" if n_pat > MAX_PATIENTS_PLOT else ""))
    panels = keep
    plot = adata.copy()
    pals = {}
    for c in {c for _, c, _ in panels}:
        ordered = isinstance(plot.obs[c].dtype, pd.CategoricalDtype) and plot.obs[c].cat.ordered
        if not ordered:
            plot.obs[c] = plot.obs[c].astype(str).astype("category")
        opal = ordinal_palette(plot.obs[c], c)            # WHO score / severity / timepoint: gradient, healthy grey
        if opal:                                           # legend in gradient order: healthy first, then low -> high
            plot.obs[c] = plot.obs[c].cat.reorder_categories(list(opal))
            plot.uns[f"{c}_colors"] = [opal[k] for k in plot.obs[c].cat.categories]
        if c in ("annotL2", "annotL1"):                   # compartment colours (shades of one hue per L1)
            pal = annot_palette(plot.obs[c].cat.categories)
            if pal:
                plot.uns[f"{c}_colors"] = [pal[k] for k in plot.obs[c].cat.categories]
                pals[c] = pal
    nrow = -(-len(panels) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(26 * ncol, 22 * nrow), squeeze=False)
    for ax, (basis, c, t) in zip(axes.ravel(), panels):
        sc.pl.embedding(plot, basis=basis, color=c, ax=ax, show=False, frameon=False, size=TEXTFS,
                        legend_loc="right margin", legend_fontsize=LEGENDFS, sort_order=False)
        if c in labelled:
            _repel_labels(ax, plot.obsm[basis], plot.obs[c].values, color_of=pals.get(c))
        ax.set_title(t, fontsize=TITLE_FS)
        ax.set_box_aspect(1)
        h, l = ax.get_legend_handles_labels()
        if h:
            ax.legend(h, l, ncol=_legend_ncol(c, len(l)), loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=LEGENDFS,
                      frameon=False, markerscale=2)
    for ax in axes.ravel()[len(panels):]:
        ax.axis("off")
    fig.suptitle(f"{title}: {plot.n_obs:,} cells", fontsize=40, fontweight="bold", y=0.985)
    fig.subplots_adjust(wspace=0.3, hspace=0.08, top=0.95, left=0.01, right=0.93)
    plt.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    log.info(f"[plot_umaps] Saved {path}")


def plot_author_annotation(adata, path, col="celltype.author"):
    """figure0: the authors' cell type labels, on the authors' UMAP (obsm X_umap_author) if the raw file had one,
    otherwise on the Harmony UMAP. Skipped (logged) when the dataset has no author labels (all NIL / missing)."""
    if col not in adata.obs or adata.obs[col].astype(str).str.strip().str.lower().isin(MISSING_VALUES | {"nil"}).all():
        log.info(f"[plot_author_annotation] No author cell types in obs['{col}']: figure0 skipped")
        return
    basis = next((b for b in ["X_umap_author", "X_umap_harmony", "X_umap"] if b in adata.obsm), None)
    if basis is None:
        log.info("[plot_author_annotation] No UMAP in obsm: figure0 skipped")
        return
    where = "author UMAP" if basis == "X_umap_author" else ("Harmony UMAP" if basis == "X_umap_harmony" else "UMAP")
    plot = sc.AnnData(obs=adata.obs[[col]].astype(str).copy())    # light object: labels + one embedding
    plot.obsm[basis] = np.asarray(adata.obsm[basis])[:, :2]
    plot_umaps(plot, [(basis, col, f"{col} ({where})")], path, f"Author annotation ({adata.obs[col].nunique()} types)",
               labelled=(col,), ncol=1)


def plot_dotplot_final(adata, path, groupby="annotL2", markers=None):
    """PBMC marker panel (markers/pbmcMarkers.csv, by L1) by cell type, lognorm, scaled per gene."""
    markers = load_markers() if markers is None else markers
    markers = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
    plot = adata.copy()
    plot.obs[groupby] = plot.obs[groupby].astype(str).astype("category")
    sc.pl.dotplot(plot, {k: v for k, v in markers.items() if v}, groupby=groupby, layer="lognorm",
                  standard_scale="var", show=False, return_fig=True).savefig(path, dpi=120, bbox_inches="tight")
    plt.close("all")
    log.info(f"[plot_dotplot_final] Saved {path}")


def plot_dotplot_diagonal(adata, path, groupby, markers=None, groupOrder=None, cells=None, layer="lognorm"):
    """Marker panel dotplot by cluster, ordered so the dots form a diagonal.
    Genes follow groupOrder (keys of markers, e.g. B, CD4T, CD8T, NK, Mono, DC, Other; a gene listed in
    several groups is kept in the first). Each cluster is placed under the group it scores highest on
    (mean of the min-max scaled cluster means of that group's genes), strongest first within a group.
    cells: optional boolean mask to plot a subset (e.g. only the subclusters)."""
    markers = load_markers() if markers is None else markers
    groupOrder = list(markers) if groupOrder is None else list(groupOrder)
    groupOrder = [g for g in groupOrder if g in markers] + [g for g in markers if g not in groupOrder]   # tolerate other files
    panel, seen = {}, set()
    for grp in groupOrder:
        genes = [g for g in markers[grp] if g in adata.var_names and g not in seen]
        seen.update(genes)
        if genes:
            panel[grp] = genes
    genes = [g for v in panel.values() for g in v]
    sub = adata if cells is None else adata[np.asarray(cells)]
    mean, _ = _cluster_means(sub, groupby, genes, layer=layer)
    scaled = (mean - mean.min()) / (mean.max() - mean.min()).replace(0, 1)
    score = pd.DataFrame({grp: scaled[v].mean(axis=1) for grp, v in panel.items()})
    best = score.idxmax(axis=1)
    rank = best.map({grp: i for i, grp in enumerate(panel)})
    order = sorted(score.index, key=lambda c: (rank[c], -score.loc[c, best[c]]))
    # small object (panel genes only) so the full matrix is never copied
    X = sub[:, genes].layers[layer]
    plot = sc.AnnData(X=sp.csr_matrix(X), var=pd.DataFrame(index=genes),
                      obs=pd.DataFrame({groupby: pd.Categorical(sub.obs[groupby].astype(str).values, categories=order)},
                                       index=sub.obs_names))
    sc.pl.dotplot(plot, panel, groupby=groupby, standard_scale="var", show=False,
                  return_fig=True).savefig(path, dpi=120, bbox_inches="tight")
    plt.close("all")
    log.info(f"[plot_dotplot_diagonal] {len(order)} clusters by {' > '.join(panel)} -> Saved {path}")


def plot_composition(adata, path, groupBy, groupOrder=None, celltype="annotL2", sample="sample"):
    """Stacked bars: mean per-sample cell type proportion for each group (n samples under each bar)."""
    per_sample = pd.crosstab(adata.obs[sample], adata.obs[celltype].astype(str), normalize="index")
    group = adata.obs.groupby(sample, observed=True)[groupBy].first().astype(str)
    comp = per_sample.groupby(group).mean()
    order = [g for g in (groupOrder or []) if g in comp.index] + sorted(g for g in comp.index if g not in (groupOrder or []))
    comp, n = comp.loc[order], group.value_counts()
    ax = comp.plot.bar(stacked=True, figsize=(2 + 0.8 * len(comp), 8), width=0.85, colormap="tab20")
    ax.set_xticklabels([f"{g}\n(n={n[g]})" for g in comp.index], rotation=0)
    ax.set_xlabel(groupBy); ax.set_ylabel("Mean proportion of cells per sample")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=9, title=celltype)
    plt.tight_layout(); plt.savefig(path, dpi=120, bbox_inches="tight"); plt.close("all")
    log.info(f"[plot_composition] Saved {path}")
