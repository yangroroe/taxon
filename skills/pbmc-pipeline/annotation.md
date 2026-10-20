# Filling in `<ds>.claude.output.csv`

One row per cluster in `clustR3sub` (or `clustR3` when `SUBCLUSTER = {}`). RUN 2 stops with an error if a
cluster is missing or has no `celltype`.

| Column | Fill with |
|---|---|
| `cluster` | pre-filled, e.g. `7`, `28.2` — do not edit |
| `celltype` | an L2 label from the vocabulary below, or `lowQual` / `doublet` |
| `L1` | the matching L1 from the vocabulary (`LymT4`, `MyeMn`, ...). **Always fill it**: left blank, the pipeline uses the text before `_` (`LymT41`), which is not an L1 group. Use `lowQual` / `doublet` for those rows |
| `confidence` | `high` / `medium` / `low` |
| `flag` | `none`, or `lowQual` (drop the cluster but keep its label). `recluster` stops RUN 2 — subcluster it via `SUBCLUSTER` and redo RUN 1 instead |
| `evidence` | one line: the markers / numbers that decided it, e.g. `CD3D CD8A GZMK high, SLC4A10 TRAV1-2 high -> MAIT` |

`lowQual` and `doublet` rows (and `flag = lowQual`) are removed in RUN 2.

## First: subcluster or not

`SUBCLUSTER` cluster numbers belong to one clustering only. After a change to QC, `INTEGRATE_BY`, `RES` or 0raw,
the old numbers point at different clusters, so the subcluster rows (parent column filled) and
`dotplot_clustR3sub.png` of that run are meaningless: judge from the clustR3 rows and `dotplot_clustR3.png`. The subclustered parents have no clustR3 row
(their subclusters replaced it); if one of them needs checking, set `SUBCLUSTER = {}` and redo RUN 1 first.

- A cluster is worth subclustering when it clearly holds two cell types from the vocabulary (e.g. MAIT markers in a
  subset of CD8 GZMK+, FOXP3/IL2RA in part of CD4 em, TRDV2/TRGV9 in part of CD8) and the minority is large enough to
  matter (roughly >10% of the cluster or a rare type you would otherwise lose).
- **None worth it**: tell the maintainer to set `SUBCLUSTER = {}` before RUN 2, and fill the CSV with one row per **clustR3**
  cluster (replace the template's subcluster rows).
- **Some worth it**: list them with the evidence and stop. the maintainer sets `SUBCLUSTER = {cluster: 0.8, ...}` and redoes
  RUN 1; annotate after that, at `clustR3sub` level.

## Inputs to read

- `<ds>.claude.geneexp.csv`: one row per clustR3 cluster: `n_cells`, `pct_cells`, `n_patients`, `top_patient_frac`,
  `median_nGene/nCount/pctMT`, `nearest_clusters`, `top_markers`, and `<gene>_mean` / `<gene>_pct` for every panel gene.
- `<ds>.claude.markers.csv`: top 30 Wilcoxon markers per cluster (`scores`, `logfoldchanges`, `pct_in`, `pct_out`).
- Subcluster rows: geneexp has a `parent` column; markers have `reference = sibling subclusters` (relative to the
  parent, not to all cells). Plain clusters have `reference = all clusters`.
- `figures/<ds>.annot.dotplot_clustR3.png` and `dotplot_clustR3sub.png`: clusters sorted so the dots form a diagonal (B, CD4T, CD8T, NK, Mono, DC, Other).

## Label vocabulary

Source of truth: `/home/ouyangjfc/home/yylim/datasets/pipeline/markers/pbmcMarkers.csv` (re-read it; it may have changed).
Only these labels (plus `lowQual`, `doublet`). If a cluster fits none, say so to the maintainer rather than inventing a label.

| L1 | celltype (L2) | positive markers (`-` = negative) |
|---|---|---|
| LymBC | LymBC1_naiveB | CD19 CD79A IL4R TCL1A |
| LymBC | LymBC2_memB | CD19 CD79A CD27 TNFRSF13B |
| LymBC | LymBC3_plasmaB | MZB1 TNFRSF13B TNFRSF17 |
| LymNK | LymNK1_CD56NK | KLRD1 KLRF1 NCAM1 XCL1 |
| LymNK | LymNK2_CD16NK | KLRD1 KLRF1 FCER1G FCGR3A |
| LymNK | LymNK3_AdapNK | KLRD1 KLRF1 KLRC2 PRDM1 |
| LymNK | LymNK4_ILC | KLRD1 KLRF1 IL7R KIT |
| LymT4 | LymT41_CD4Tnaive | CD3D CD3E CD4 CD27 CCR7 SELL |
| LymT4 | LymT42_CD4Tem | CD3D CD3E CD4 CD27 CCR6 FAS GZMK |
| LymT4 | LymT43_CD4Treg | CD3D CD3E CD4 CD27 FOXP3 IL2RA |
| LymT4 | LymT44_CD4Tcyto | CD3D CD3E CD4 CD27 GZMB GZMH |
| LymT8 | LymT81_CD8Tnaive | CD3D CD3E CD8A CD8B CCR7 SELL |
| LymT8 | LymT82_CD8Tgzmk | CD3D CD3E CD8A CD8B FAS GZMK |
| LymT8 | LymT83_CD8Tgzmb | CD3D CD3E CD8A CD8B GZMB GZMH |
| LymT8 | LymT84_CD8Tmait | CD3D CD3E CD8A CD8B SLC4A10 TRAV1-2 |
| LymTn | LymTn1_dnT | CD3D CD3E -CD4 -CD8A FXYD2 PTPN3 |
| LymTn | LymTn2_gdT | CD3D CD3E -CD4 -CD8A TRDV2 TRGV9 |
| MyeDC | MyeDC1_pDC | CD68 IL3RA IRF7 LILRA4 |
| MyeDC | MyeDC2_cDC2 | CD68 CD1C CLEC10A |
| MyeDC | MyeDC3_cDC1 | CD68 CLEC9A XCR1 |
| MyeMn | MyeMn1_CD14Mono | CD68 CD14 S100A8 |
| MyeMn | MyeMn2_CD16Mono | CD68 FCGR3A LST1 |
| MyeMn | MyeMn3_Macro | CD68 C1QA WNT5A |
| MyeMn | MyeMn4_Neu | CD68 CEACAM8 MPO |
| Other | Other1_HSPC | CD34 SPINK2 |
| Other | Other2_Platelet | PF4 PPBP |
| Other | Other3_RBC | HBB |

## How to decide

1. **Lineage first** (B / T / NK / myeloid / other) from the lineage genes, then the subtype within it.
2. **lowQual**: low `median_nGene` / `median_nCount` vs similar clusters, high `median_pctMT`, top markers dominated by
   MALAT1, NEAT1, MT- or ribosomal genes, and no clear lineage marker.
3. **doublet**: two lineages high in the same cluster (CD3D + CD14/S100A8, CD3D + CD79A, CD79A + CD14, NK + Mono),
   usually with higher `median_nGene` / `median_nCount` than either parent lineage. Platelet genes (PF4, PPBP) on top of
   another lineage = platelet-bound cells; label by the other lineage unless the platelet signal dominates.
4. **Patient-specific**: `top_patient_frac` > ~0.5 means one patient drives the cluster. Still label it by markers, but
   mention it in `evidence` and set `confidence` no higher than `medium`.
5. **Mixed clusters**: if one cluster holds two cell types (e.g. MAIT inside CD8 GZMK+, Treg inside CD4 em), do not
   force a label: recommend adding it to `SUBCLUSTER` and redoing RUN 1.
6. Rare types in PBMC (`MyeMn3_Macro`, `MyeMn4_Neu`, `LymNK4_ILC`, `MyeDC3_cDC1`) need their specific markers clearly
   expressed (`_pct` well above other clusters), not just a weak signal.
7. Fill every row, then show the maintainer a summary (cluster -> label, confidence, anything low-confidence or flagged)
   before RUN 2 is started.
