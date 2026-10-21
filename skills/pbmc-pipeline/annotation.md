# Filling in `<ds>.claude.output.csv`

One row per cluster in `clustR3sub` after a subclustering pass, otherwise `clustR3`. RUN 2 stops with an error if a
cluster is missing or has no `celltype`.

| Column | Fill with |
|---|---|
| `cluster` | pre-filled, e.g. `7`, `28.2` — do not edit |
| `celltype` | an L2 label from the vocabulary below, or `lowQual` / `doublet` |
| `L1` | the matching L1 from the vocabulary (`LymT4`, `MyeMn`, ...). **Always fill it**: left blank, the pipeline uses the text before `_` (`LymT41`), which is not an L1 group. Use `lowQual` / `doublet` for those rows |
| `confidence` | `high` / `medium` / `low` |
| `flag` | `none`, or `lowQual` (drop the cluster but keep its label). `recluster` stops RUN 2 — add it to `SUBCLUSTER_RES` and run the subclustering pass instead |
| `evidence` | one line: the markers / numbers that decided it, e.g. `CD3D CD8A GZMK high, SLC4A10 TRAV1-2 high -> MAIT` |

`lowQual` and `doublet` rows (and `flag = lowQual`) are removed in RUN 2.

## Subclusters (you choose them)

RUN 1 (`SUBCLUSTER = False`) only clusters (clustR3) and never subclusters. Read the clustR3 tables and dotplot and
list the clusters that clearly hold two cell types (e.g. MAIT in CD8 GZMK+, FOXP3/IL2RA in part of CD4 em,
TRDV2/TRGV9 in part of CD8, cDC1 in cDC2) with the minority large enough to matter (~>10% or a rare type).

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
  `top_markers_vs_siblings` (what separates it inside its parent), and `<gene>_mean` / `<gene>_pct` for every panel gene.
  Position: `nearest_clusters` (3 closest clusters by Harmony PCA centroid) and `umap_x` / `umap_y` (Harmony UMAP
  centroid). Use nearest_clusters for neighbours; UMAP distances between far-apart groups are not reliable.
- `<ds>.claude.markers.csv`: top 30 Wilcoxon markers per cluster, `reference = all clusters` (vs the whole dataset)
  and, for subclusters, `reference = sibling subclusters` (vs the other subclusters of the same parent). Read
  `top_markers` in geneexp first; open this file only for clusters you cannot call from it.
- `figures/<ds>.annot.dotplot_clustR3.png` and `dotplot_clustR3sub.png`: clusters sorted so the dots form a diagonal (B, CD4T, CD8T, NK, Mono, DC, Other).

## Label vocabulary

Source of truth: the dataset's marker file, `MARKERS` in its annot.py User Input (default `pbmcMarkers.csv` in
`/home/ouyangjfc/home/yylim/datasets/pipeline/markers/`; re-read it, it may have changed). The table below is
the PBMC file. Other tissues (e.g. tumour immune) need their own file with the same columns and their own
vocabulary; never force PBMC labels onto them.
Only these labels (plus `lowQual`, `doublet`). Rows with `Type = qc` (`Celltype = QC_genes`) are not labels:
CPA3/TPSAB1 flag mast cells, MKI67/TOP2A proliferation, MALAT1/NEAT1/MT-CO2 low quality (use them as evidence). If a cluster fits none, say so to the maintainer rather than inventing a label.

| L1 | celltype (L2) | positive markers | must be low (negative) |
|---|---|---|---|
| LymBC | LymBC1_naiveB | CD19 CD79A IL4R TCL1A IGHD | CD3D CD14 CD27 |
| LymBC | LymBC2_memB | CD19 CD79A CD27 TNFRSF13B | CD3D CD14 |
| LymBC | LymBC3_plasmaB | MZB1 TNFRSF13B TNFRSF17 | CD3D CD14 |
| LymNK | LymNK1_CD56NK | KLRD1 KLRF1 NCAM1 XCL1 | CD3D CD3E |
| LymNK | LymNK2_CD16NK | KLRD1 KLRF1 FCER1G FCGR3A | CD3D CD3E |
| LymNK | LymNK3_AdapNK | KLRD1 KLRF1 KLRC2 PRDM1 | CD3D CD3E |
| LymNK | LymNK4_ILC | KLRD1 KLRF1 IL7R KIT | CD3D CD3E |
| LymT4 | LymT41_CD4Tnaive | CD27 CD3D CD3E CD4 CCR7 SELL | CD8A CD8B GZMB GZMK |
| LymT4 | LymT42_CD4Tem | CD27 CD3D CD3E CD4 CCR6 FAS GZMK | CD8A CD8B |
| LymT4 | LymT43_CD4Treg | CD27 CD3D CD3E CD4 FOXP3 IL2RA CTLA4 | CD8A CD8B |
| LymT4 | LymT44_CD4Tcyto | CD27 CD3D CD3E CD4 GZMB GZMH | CD8A CD8B |
| LymT8 | LymT81_CD8Tnaive | CD3D CD3E CD8A CD8B CCR7 SELL | CD4 GZMB GZMK |
| LymT8 | LymT82_CD8Tgzmk | CD3D CD3E CD8A CD8B FAS GZMK | CD4 |
| LymT8 | LymT83_CD8Tgzmb | CD3D CD3E CD8A CD8B GZMB GZMH | CD4 |
| LymT8 | LymT84_CD8Tmait | CD3D CD3E CD8A CD8B SLC4A10 TRAV1-2 KLRB1 | CD4 |
| LymTn | LymTn1_dnT | CD3D CD3E FXYD2 PTPN3 | CD4 CD8A |
| LymTn | LymTn2_gdT | CD3D CD3E TRDV2 TRGV9 TRDC | CD4 CD8A |
| MyeDC | MyeDC1_pDC | CD68 IL3RA IRF7 LILRA4 | CD14 CD1C |
| MyeDC | MyeDC2_cDC2 | CD68 CD1C CLEC10A | - |
| MyeDC | MyeDC3_cDC1 | CD68 CLEC9A XCR1 | - |
| MyeMn | MyeMn1_CD14Mono | CD68 CD14 S100A8 | FCGR3A |
| MyeMn | MyeMn2_CD16Mono | CD68 FCGR3A LST1 | CD14 |
| MyeMn | MyeMn3_Macro | CD68 C1QA WNT5A | - |
| MyeMn | MyeMn4_Neu | CD68 CEACAM8 MPO CSF3R FCGR3B | - |
| Other | Other1_HSPC | CD34 SPINK2 | - |
| Other | Other2_Platelet | PF4 PPBP | - |
| Other | Other3_RBC | HBB | - |

## How to decide

1. **Lineage first** (B / T / NK / myeloid / other) from the lineage genes, then the subtype within it.
   **Negatives must be low**: a label needs its positive markers clearly expressed AND its negative markers
   (`Dir = neg`, last column above) low, roughly < 15% of cells and clearly below the lineage they mark
   (e.g. CD8T: CD4 low; CD4T: CD8A/CD8B low; NK: CD3D/CD3E low; naive T: GZMB/GZMK low; CD14 mono: FCGR3A low).
   A failed negative lowers `confidence` (medium or low) or points to a doublet / mixed cluster. Cite one
   negative in `evidence`, e.g. `CD8A 84%, CCR7 58%; CD4 2%`.
2. **lowQual**: low `median_nGene` / `median_nCount` vs similar clusters, high `median_pctMT`, top markers dominated by
   MALAT1, NEAT1, MT- or ribosomal genes, and no clear lineage marker.
3. **doublet**: two lineages high in the same cluster (CD3D + CD14/S100A8, CD3D + CD79A, CD79A + CD14, NK + Mono),
   usually with higher `median_nGene` / `median_nCount` than either parent lineage. Platelet genes (PF4, PPBP) on top of
   another lineage = platelet-bound cells; label by the other lineage unless the platelet signal dominates.
4. **Patient-specific**: `top_patient_frac` > ~0.5 means one patient drives the cluster. Still label it by markers, but
   mention it in `evidence` and set `confidence` no higher than `medium`.
5. **Mixed clusters**: if one cluster holds two cell types (e.g. MAIT inside CD8 GZMK+, Treg inside CD4 em), do not
   force a label: recommend subclustering it (`SUBCLUSTER_RES`) or a higher resolution if it is already a subcluster.
6. Rare types in PBMC (`MyeMn3_Macro`, `MyeMn4_Neu`, `LymNK4_ILC`, `MyeDC3_cDC1`) need their specific markers clearly
   expressed (`_pct` well above other clusters), not just a weak signal.
7. **Position check (after labelling, before the summary)**: for each cluster, its `nearest_clusters` should mostly
   share its L1 lineage (e.g. a CD4 naive cluster next to other LymT4 / LymT8 clusters; monocytes next to
   monocytes / DCs), and within a lineage the order should make sense (naive -> memory -> effector T;
   naive -> memory B -> plasma). If the neighbours are another lineage, re-check the cluster as a doublet,
   mislabel or transitional state: lower `confidence` and say so in `evidence` (e.g. `nearest: 15, 17 (mono)`).
   Position is a check, never a decider: it does not override clear marker evidence.
8. Fill every row, then show the maintainer a summary (cluster -> label, confidence, anything low-confidence or flagged)
   before RUN 2 is started.
