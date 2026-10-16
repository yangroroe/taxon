"""
cellPipe.py — shared preprocessing functions for public single-cell datasets (PBMC, scPert).

Raw step (xxx.0raw.py) uses:
    setup_logger, log_summary, ensure_raw_counts, computeQC, plot_qc_histograms,
    remove_unexpressed_genes, dedup_genes, drop_incomplete_samples, applyQC,
    check_raw_output, write_meta_csvs

Contract guaranteed by check_raw_output() for xxx.0raw.h5ad (consumed by xxx.annot.py):
    - X holds raw (integer-valued, non-negative) counts
    - var_names are unique gene symbols
    - obs_names (barcodes) are unique
    - obs has the standard metadata columns with no missing values
    - only QC-passed cells are kept
"""
import logging

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns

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


def setup_logger(log_path, name, QC):
    """Log to file and stdout. The file is overwritten on each run, so it always describes
    the latest run. First line: name, pass and cellPipe version, e.g.
    'Su20.0raw | Pass 1 (explore) | cellPipe 516855b' (QC is None = pass 1).
    Returns the root logger."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[logging.FileHandler(log_path, mode="w"), logging.StreamHandler()],
        force=True,
    )
    logging.getLogger("harmonypy").setLevel(logging.WARNING)
    logger = logging.getLogger()
    run = "Pass 1 (explore)" if QC is None else f"Pass 2 (apply QC = {QC})"
    logger.info(f"{name} | {run} | cellPipe {pipeline_version()}")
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


def plot_qc_histograms(adata, pdf_path, thresholds=None):
    """QC histogram PDF used to choose and check cutoffs.
    Pages: one linear histogram per QC metric, then nCount and nGene again on a
    log x-axis (the low tail being cut is easier to see).
    thresholds: dict as passed to applyQC; cutoffs are drawn as dashed red lines,
    labelled with the cutoff and the cells it removes on its own. Pages without a
    cutoff say so (None in the 1st pass = explore mode, no lines)."""
    explore = thresholds is None
    thresholds = thresholds or {}
    cutoff_names = {"pctMT": ["minPctMT", "maxPctMT"], "nGene": ["minGene", "maxGene"], "nCount": ["minCount", "maxCount"]}
    pages = [(col, xlabel, title, False) for col, xlabel, title in QC_HISTS]
    pages += [("nCount", "Total counts per cell (log scale)", "UMI count per cell (log scale)", True),
              ("nGene", "Number of genes detected per cell (log scale)", "Genes detected per cell (log scale)", True)]
    with PdfPages(pdf_path) as pdf:
        for col, xlabel, title, logx in pages:
            plt.figure()
            if logx:
                sns.histplot(x=adata.obs[col].clip(lower=1), bins=100, log_scale=True)
            else:
                sns.histplot(data=adata.obs, x=col, bins=50, kde=False)
            drawn = False
            for name in cutoff_names.get(col, []):
                v = thresholds.get(name)
                if v is None:
                    continue
                n_removed = int((~QC_RULES[name](adata.obs, v)).sum())
                plt.axvline(v, color="red", linestyle="--", linewidth=1,
                            label=f"{name} = {v:g} ({n_removed:,} cells removed)")
                drawn = True
            if drawn:
                plt.legend(loc="upper right", fontsize=9)
            else:
                note = "Explore mode: no cutoffs set" if explore else "No cutoff applied"
                plt.text(0.98, 0.97, note, transform=plt.gca().transAxes, ha="right", va="top",
                         fontsize=9, color="dimgray",
                         bbox=dict(boxstyle="round", facecolor="white", edgecolor="lightgray", alpha=0.9))
            plt.xlabel(xlabel)
            plt.ylabel("Number of cells")
            plt.title(title)
            pdf.savefig()
            plt.close()
    log.info(f"Saved {pdf_path.rsplit('/', 1)[-1]}")


# cutoff name -> rule returning the cells that PASS (inclusive); order = order applied
QC_RULES = {
    "minPctMT": lambda o, v: o["pctMT"] >= v,
    "maxPctMT": lambda o, v: o["pctMT"] <= v,
    "minCount": lambda o, v: o["nCount"] >= v,
    "maxCount": lambda o, v: o["nCount"] <= v,
    "minGene":  lambda o, v: o["nGene"] >= v,
    "maxGene":  lambda o, v: o["nGene"] <= v,
}


def applyQC(adata, minCount=None, maxCount=None, minGene=None, maxGene=None,
            minPctMT=None, maxPctMT=None, keep_barcodes=None):
    """Apply cell QC cutoffs (inclusive) one at a time, logging each cutoff and the
    cells remaining after it. None = cutoff not applied.
    keep_barcodes: optional extra dataset-specific filter (e.g. outlier removal)."""
    values = {"minPctMT": minPctMT, "maxPctMT": maxPctMT, "minCount": minCount, "maxCount": maxCount,
              "minGene": minGene, "maxGene": maxGene}
    keep = pd.Series(True, index=adata.obs_names)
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
