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

`MARKERS` in the dataset's annot.py (a file in the `markers/` folder next to `cellPipe.py`, found with `cp.marker_path(MARKERS)`; default
`pbmcMarkers.csv`). Re-read it every time; never rely on memory or on genes written in these instructions.
To add or change markers, edit that file only.

| Column | Meaning |
|---|---|
| `Celltype` | the label (L2) to write in `celltype` |
| `L1` | its lineage group (also the dotplot group) |
| `Type` | `lineage` (shared by the lineage), `marker` (specific to this type), `negative`, or `qc` |
| `Dir` | `pos` = should be expressed; `neg` = should be low |
| `Gene` | gene symbol (also a `<gene>_pct` / `<gene>_mean` column in geneexp) |
| `Note` | (if present) cell-type caveats, e.g. a gene that is lowly detected or not a clean negative |

- Labels are the `Celltype` values whose `Type` is not `qc`, plus `lowQual` and `doublet`. If a cluster fits none,
  say so to the user rather than inventing a label.
- `Type = qc` rows are evidence only; their `L2` says what they flag (e.g. quality).
- Each tissue has its own marker file and vocabulary; never use one tissue's labels for another.

## Subclusters (you choose them)

RUN 1 (`SUBCLUSTER = False`) only clusters (clustR3) and never subclusters. Read the clustR3 tables and dotplot and
list the clusters that clearly hold two cell types of the marker file (a subtype's specific markers enriched in only
part of the cluster), with the minority large enough to matter (~>10% of the cluster, or a rare type).

- **None**: annotate clustR3 directly (template already has one row per clustR3 cluster), then RUN 2.
- **Some**: this is `run1_annot_subcluster`'s job, not the labelling skill's. It proposes the splits and owns
  `SUBCLUSTER` and `SUBCLUSTER_RES`; nothing here edits annot.py. The user runs the pass (`RUN = 1`): it loads the
  saved annot.h5ad, subclusters only those clusters (no QC, no reclustering, minutes) and rewrites the claude tables
  + template at clustR3sub level. Then annotate every row.
- A subcluster still mixed, or noise splits: `run1_annot_subcluster` changes that cluster's resolution and the user
  reruns the pass. Each pass starts again from the same clustR3, and other clusters' subclusters stay identical.
  **Delete `<ds>.claude.output.csv` before a rerun at a changed resolution.** `subclustNmarkers` numbers subclusters
  by size, so `6.0` at 0.5 is a different population from `6.0` at 0.8; a template that already holds cell types is
  kept, and if the new pass yields the same number of children or fewer, RUN 2 applies the old labels to the new
  subclusters without raising anything. Say that the labelling will have to be redone.
- Subclusters under max(100 cells, 1% of the parent) are folded into a sibling; a cluster that does not split keeps
  its clustR3 label. Sibling subclusters of the same cell type get the same label (they merge in annotL2).

## Over-clustering check (after a subclustering pass, before filling the template)

The subclustering pass also writes two tables. Read both before labelling any subcluster:

- `<ds>.claude.merge_candidates.csv`: one row per subcluster: `parent`, `n_cells`, `frac_of_parent`, `size_flag`
  (< 100 cells or < 1% of the parent), `closest_sibling` and `n_markers_vs_closest` (the sibling with the fewest DE
  genes), `distinct_flag` (< 10 DE genes vs that sibling), `merge_group` (siblings chained by merge-candidate pairs,
  e.g. `6.0+6.2+6.3`), `stability_jaccard` (only if the stability check was switched on; < 0.5 = unstable) and
  `suggestion` (`ok`, `small`, `merge with X`, `unstable`).
- `<ds>.claude.sibling_markers.csv`: one row per sibling pair: `n_up` / `n_down` / `n_total` DE genes (Wilcoxon on
  log-normalised counts, <= 2000 cells per subcluster, genes in >= 10% of either side, adj p < 0.05, |logFC| > 1),
  `merge_candidate`, and the top genes up in each side (`top_up_in_a`, `top_up_in_b`).

Rules:
- Subclusters of one `merge_group` (or a pair with `merge_candidate = True`) get the **same `celltype`** unless the
  marker file clearly justifies different labels: the separating genes (`top_up_in_a` / `top_up_in_b`, plus the
  marker-file `_pct`) are specific markers of two different marker-file cell types, several-fold apart. A few DE genes
  that are lineage-generic, ribosomal / MT, stress / interferon or patient-driven do not justify a split.
- Note it in `evidence` on every flagged row: `merge: same label as <sibling> (<n> DE genes)`, or, when you keep them
  apart, `kept apart from <sibling> (<n> DE genes): <gene> a/b%` with the deciding genes.
- `small` rows: label by markers as usual, cap `confidence` at `medium` and say `small` in `evidence`.
- `unstable` rows: a weak point (see Confidence); if all of a parent's subclusters are unstable, prefer one label.
- Many merge candidates under one parent mean its resolution was too high: tell the user, and let
  `run1_annot_subcluster` lower that parent's value (or drop it) before the user reruns the pass. The deletion rule
  above applies to that rerun too.
- In the summary for the user, list the merge groups and which you labelled the same or kept apart.

## Inputs to read

- After a subclustering pass: `<ds>.claude.merge_candidates.csv` and `<ds>.claude.sibling_markers.csv` (see Over-clustering check above).

- `<ds>.claude.geneexp.csv`: one row per cluster to annotate: `parent`, `n_cells`, `pct_of_parent`, `n_patients`,
  `top_patient_frac`, `median_nGene/nCount/pctMT`, `top_markers` (vs the whole dataset: identity),
  `top_markers_vs_siblings` (what separates it inside its parent), and for every marker-file gene `<gene>_pct`
  (% of the cluster's cells with any count of the gene) and `<gene>_mean` (mean log-normalised expression).
  Position: `nearest_clusters` (3 closest clusters by Harmony PCA centroid) and `umap_x` / `umap_y` (Harmony UMAP
  centroid). Use nearest_clusters for neighbours; UMAP distances between far-apart groups are not reliable.
- `<ds>.claude.markers.csv`: top 30 Wilcoxon markers per cluster (data-driven, not limited to the marker file) with
  `logfoldchanges` and `pct_in` / `pct_out` (% expressing inside the cluster vs the reference),
  `reference = all clusters` and, for subclusters, `reference = sibling subclusters`. Read it for **every** cluster
  (step 2 of How to decide): it is the independent check on the marker-file call.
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
- `nearest_clusters` mostly of another L1;
- the cluster's own top markers (`claude.markers.csv`) do not support the call (step 2).

**high** = no weak points. **medium** = exactly one. **low** = two or more, or a mixed cluster labelled by its
majority. `lowQual` / `doublet` rows: **high** when the pattern is clear, **medium** when borderline or the cluster is
tiny (< ~30 cells, too small to call). Name the weak points in `evidence`.

## How to decide (in this order)

1. **Gene expression decides.** Lineage first (from lineage positives), then the subtype (marker positives), and
   check the label's negatives are low. A failed negative lowers `confidence` or points to a doublet / mixed cluster.
2. **Cross-check with the cluster's own markers (`claude.markers.csv`, every cluster).** The marker-file call
   should be visible in the cluster's top 30 vs all clusters (and vs siblings for subclusters):
   - **high** needs it: the label's lineage / subtype genes, or genes known for that type, among the top markers with
     `pct_in` well above `pct_out`. If they are absent it is a weak point, not a reason to relabel. Relabel only when
     the top markers clearly describe another *specific* type; top markers that are just lineage-generic (shared by
     the whole lineage) do not argue against a subtype.
   - Rare / low-detection subtypes: their defining genes often sit at ~5-20% because of dropout and miss the top 30.
     Keep the label when several of the type's genes are enriched together (several-fold above every other cluster
     of the lineage) and the cluster's share of the lineage fits the expected frequency; cap confidence at medium.
   - **lowQual** needs it: top markers dominated by MT- / ribosomal / `qc` genes with low fold change, or no lineage
     genes. Strong lineage genes (high fold change, high `pct_in`) on top mean a real population with low depth:
     lower to `medium` / `low` or label the lineage instead. Check that the type is not one with naturally low nGene.
   - **doublet** needs it: genes of the second lineage among the top 30 (vs all or vs siblings). If they appear only in
     the marker-file `_pct`, not in the top markers, the call is `medium` at most.
   - Top markers naming a type missing from the marker file: report it to the user (and suggest marker-file rows).
   Cite the deciding top marker in `evidence` as `GENE in/out%`, e.g. `<gene> 87/3%`.
3. **lowQual**: low `median_nGene` / `median_nCount` vs similar clusters, high `median_pctMT`, top markers dominated by
   MT- / ribosomal genes or the marker file's quality (`qc`) genes, and no clear lineage.
4. **doublet**: lineage positives of two lineages high in the same cluster, usually with higher `median_nGene` /
   `median_nCount` than either lineage alone. A small cell-fragment signal (e.g. platelet genes) on top of a clear
   lineage = cells carrying that fragment; label by the clear lineage unless the fragment signal dominates.
5. **Patient-specific**: `top_patient_frac` > ~0.5 means one patient drives the cluster. Still label it by markers, but
   mention it in `evidence` and set `confidence` no higher than `medium`.
6. **Mixed clusters**: do not force a label: recommend subclustering it (`SUBCLUSTER_RES`) or a higher resolution if
   it is already a subcluster.
7. **Rare types** need their specific markers clearly enriched (`_pct` well above every other cluster), not a weak signal.
   **Macrophages are genuinely rare in PBMC** (blood carries monocytes, not tissue macrophages), so `MyeMn3_Macro` is a high bar:
   call it only when `C1QA` / `C1QB` come with strong `WNT5A` (all clearly enriched over every other cluster). `C1QA` / `C1QB` alone on a
   monocyte-like cluster (CD14 / FCGR3A / LST1 positive, `WNT5A` near 0) is a C1Q+ monocyte, common in inflammation such as COVID-19: label it
   `MyeMn2_CD16Mono` (or `MyeMn1_CD14Mono` if CD14 dominates) and name the C1Q genes in `evidence`.
8. **Position check (after labelling, before the summary)**: each cluster's `nearest_clusters` should mostly share its
   L1, and within a lineage the order should make sense (e.g. naive -> memory -> effector). If the neighbours are
   another lineage, re-check it as a doublet, mislabel or transitional state: lower `confidence` and say so in
   `evidence` (e.g. `nearest: 15, 17 (other lineage)`). Position never overrides clear marker evidence.
   **Compare with the PBMC reference layout** (`markers/umap-reference/`, from healthy donors; disease can shift
   neighbours, so weigh it less for disease cohorts): `pbmcNeighbours_healthy.csv` lists, for each cell type, the types that are usually among its
   3 nearest by Harmony-PCA centre (`freq` = share of datasets). For each labelled cluster, map its `nearest_clusters`
   to their labels and check that at least one is the same type or a reference neighbour with `freq` >= 0.5 (use rows
   with `n_datasets_both` >= 3; Other types and types seen in 1-2 datasets are not reliable). No match = a weak point
   and a reason to re-check the label. Then look at the whole map: the labelled UMAP (figure 3) should follow the
   overall trend of `pbmcUMAPreference_<state>.png` (CD4/CD8 naive -> memory -> effector CD8 -> NK continuum; B
   branch; monocytes with DCs; small Other types apart). Orientation differs between datasets; compare
   relationships, not coordinates. Report big departures in the summary (e.g. NK sitting with monocytes).
9. Fill every row, then show the user a summary (cluster -> label, confidence, anything low-confidence or flagged)
   before RUN 2 is started. Clusters that fit no type of the marker file are handled as in the next section first.

## Unclear clusters or genes

Applies to (a) a cluster whose expression fits no cell type of the marker file (its specific genes point somewhere the
panel does not cover), after ruling out lowQual, doublet, stress / interferon response, a single patient and ambient
genes; and (b) a marker gene that behaves unexpectedly in this dataset (absent from the type it marks, or high in a type
it should not mark).

1. Pick 3-6 genes that make the cluster unusual: high `pct_in`, low `pct_out` in `claude.markers.csv` (vs all and vs
   siblings) or panel `_pct` far above every other cluster. Leave out lineage genes, ribosomal / MT / housekeeping genes.
2. The cluster keeps the closest marker-file label at `low` confidence (or `flag = lowQual` if it is clearly not a
   usable population); put the hypothesis and the genes with their % of cells in `evidence`. In the summary, list these
   clusters with the hypothesis and, if the user may want the type, suggested marker-file rows.
3. For an unexpected gene (b), tell the user whether to keep, move or drop it in the marker file, with the % evidence;
   the user decides and edits the file. Never relabel or edit the marker file yourself.
