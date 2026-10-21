# Filling in `<ds>.claude.output.csv`

One row per cluster in `clustR3sub` after a subclustering pass, otherwise `clustR3`. RUN 2 stops with an error if a
cluster is missing or has no `celltype`.

| Column | Fill with |
|---|---|
| `cluster` | pre-filled, e.g. `7`, `28.2` — do not edit |
| `celltype` | a `Celltype` from the marker file, or `lowQual` / `doublet` |
| `L1` | that cell type's `L1` from the marker file. **Always fill it** (left blank, the pipeline uses the text before `_`, which is not an L1 group). Use `lowQual` / `doublet` for those rows |
| `confidence` | `high` / `medium` / `low` |
| `flag` | `none`, or `lowQual` (drop the cluster but keep its label). `recluster` stops RUN 2 — add it to `SUBCLUSTER_RES` and run the subclustering pass instead |
| `evidence` | one line: the positives and one negative that decided it, as % of cells, e.g. `<pos1> 84%, <pos2> 58%; <neg> 2%` |

`lowQual` and `doublet` rows (and `flag = lowQual`) are removed in RUN 2.

## The marker file is the only source of genes and labels

`MARKERS` in the dataset's annot.py (a file in `/home/ouyangjfc/home/yylim/datasets/pipeline/markers/`, default
`pbmcMarkers.csv`). Re-read it every time; never rely on memory or on genes written in these instructions.
To add or change markers, edit that file only.

| Column | Meaning |
|---|---|
| `Celltype` | the label (L2) to write in `celltype` |
| `L1` | its lineage group (also the dotplot group) |
| `Type` | `lineage` (shared by the lineage), `marker` (specific to this type), `negative`, or `qc` |
| `Dir` | `pos` = should be expressed; `neg` = should be low |
| `Gene` | gene symbol (also a `<gene>_pct` / `<gene>_mean` column in geneexp) |

- Labels are the `Celltype` values whose `Type` is not `qc`, plus `lowQual` and `doublet`. If a cluster fits none,
  say so to the maintainer rather than inventing a label.
- `Type = qc` rows are evidence only; their `L2` says what they flag (e.g. quality, proliferation, mast cells).
- Each tissue has its own marker file and vocabulary; never use one tissue's labels for another.

## Subclusters (you choose them)

RUN 1 (`SUBCLUSTER = False`) only clusters (clustR3) and never subclusters. Read the clustR3 tables and dotplot and
list the clusters that clearly hold two cell types of the marker file (a subtype's specific markers enriched in only
part of the cluster), with the minority large enough to matter (~>10% of the cluster, or a rare type).

- **None**: annotate clustR3 directly (template already has one row per clustR3 cluster), then RUN 2.
- **Some**: give the maintainer `SUBCLUSTER_RES = {"6": 0.8, "8": 1.0, ...}` and stop. the maintainer sets `SUBCLUSTER = True`, keeps
  `RUN = 1` and runs: it loads the saved annot.h5ad, subclusters only those clusters (no QC, no reclustering, minutes)
  and rewrites the claude tables + template at clustR3sub level. Then annotate every row.
- A subcluster still mixed, or noise splits: change that cluster's resolution in `SUBCLUSTER_RES` and rerun the
  subclustering pass. Each pass starts again from the same clustR3, and other clusters' subclusters stay identical.
- Subclusters under max(100 cells, 1% of the parent) are folded into a sibling; a cluster that does not split keeps
  its clustR3 label. Sibling subclusters of the same cell type get the same label (they merge in annotL2).

## Inputs to read

- `<ds>.claude.geneexp.csv`: one row per cluster to annotate: `parent`, `n_cells`, `pct_of_parent`, `n_patients`,
  `top_patient_frac`, `median_nGene/nCount/pctMT`, `top_markers` (vs the whole dataset: identity),
  `top_markers_vs_siblings` (what separates it inside its parent), and for every marker-file gene `<gene>_pct`
  (% of the cluster's cells with any count of the gene) and `<gene>_mean` (mean log-normalised expression).
  Position: `nearest_clusters` (3 closest clusters by Harmony PCA centroid) and `umap_x` / `umap_y` (Harmony UMAP
  centroid). Use nearest_clusters for neighbours; UMAP distances between far-apart groups are not reliable.
- `<ds>.claude.markers.csv`: top 30 Wilcoxon markers per cluster with `pct_in` / `pct_out` (% expressing inside the
  cluster vs the reference), `reference = all clusters` and, for subclusters, `reference = sibling subclusters`.
  Read `top_markers` in geneexp first; open this file only for clusters you cannot call from it.
- `figures/<ds>.annot.dotplot_clustR3.png` (and `_clustR3sub.png`): marker-file genes by L1 group, clusters in
  diagonal order; dot size = % expressing, colour = mean expression.

## Reading % of cells expressing (`_pct`)

`_pct` is the main evidence; `_mean` confirms it. Always compare a cluster with the other clusters, not only with a
fixed number: lowly expressed genes are detected in only part of the cells that truly express them (dropout), and
very abundant genes leak a low background into every cluster (ambient RNA).

- **Lineage positives** (`Type = lineage`, `Dir = pos`): expressed in most cells of the cluster (typically > ~50%) and
  clearly above clusters of other lineages.
- **Subtype positives** (`Type = marker`, `Dir = pos`): judge by enrichment, several-fold above other clusters of the
  same lineage (or above siblings). Some true markers reach only 10–30% because of dropout; that is still evidence
  when the other clusters are near 0. Use several positives together, never one gene alone.
- **Negatives** (`Dir = neg`): low, roughly < 15% of cells and near the background seen in clusters that should not
  express them. A negative clearly above background lowers confidence or points to a doublet / mixed cluster.
- **Mixed cluster**: a subtype's markers enriched but only in a minority (~10–40%) while the rest of the cluster
  looks like another type.

## Confidence (count the weak points)

A weak point is any of:
- a negative above ~15% or clearly above background;
- subtype markers only modestly enriched (less than ~2-3x the other clusters of the lineage) or carried by one gene;
- a competing label almost as well supported (e.g. a sibling subtype's markers also enriched);
- patient-driven (`top_patient_frac` > ~0.5);
- quality warning without being lowQual (lower nGene than its lineage, raised pctMT, stress genes on top);
- `nearest_clusters` mostly of another L1.

**high** = no weak points. **medium** = exactly one. **low** = two or more, or a mixed cluster labelled by its
majority. `lowQual` / `doublet` rows: **high** when the pattern is clear, **medium** when borderline or the cluster is
tiny (< ~30 cells, too small to call). Name the weak points in `evidence`.

## How to decide (in this order)

1. **Gene expression decides.** Lineage first (from lineage positives), then the subtype (marker positives), and
   check the label's negatives are low. A failed negative lowers `confidence` or points to a doublet / mixed cluster.
2. **lowQual**: low `median_nGene` / `median_nCount` vs similar clusters, high `median_pctMT`, top markers dominated by
   MT- / ribosomal genes or the marker file's quality (`qc`) genes, and no clear lineage.
3. **doublet**: lineage positives of two lineages high in the same cluster, usually with higher `median_nGene` /
   `median_nCount` than either lineage alone. A small cell-fragment signal (e.g. platelet genes) on top of a clear
   lineage = cells carrying that fragment; label by the clear lineage unless the fragment signal dominates.
4. **Patient-specific**: `top_patient_frac` > ~0.5 means one patient drives the cluster. Still label it by markers, but
   mention it in `evidence` and set `confidence` no higher than `medium`.
5. **Mixed clusters**: do not force a label: recommend subclustering it (`SUBCLUSTER_RES`) or a higher resolution if
   it is already a subcluster.
6. **Rare types** need their specific markers clearly enriched (`_pct` well above every other cluster), not a weak signal.
7. **Position check (after labelling, before the summary)**: each cluster's `nearest_clusters` should mostly share its
   L1, and within a lineage the order should make sense (e.g. naive -> memory -> effector). If the neighbours are
   another lineage, re-check it as a doublet, mislabel or transitional state: lower `confidence` and say so in
   `evidence` (e.g. `nearest: 15, 17 (other lineage)`). Position never overrides clear marker evidence.
8. Fill every row, then show the maintainer a summary (cluster -> label, confidence, anything low-confidence or flagged)
   before RUN 2 is started.
