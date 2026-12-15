# Figures 0-3 of the cellPipe annot.py pipeline, and how to recreate them for a new dataset

Written 2026-12-09 from `cellPipe.py` (`plot_umaps`, `_repel_labels`, `annot_palette`, `plot_author_annotation`, `plot_dotplot`)
and `skills/pbmc-pipeline/bundle/templates/annot.template.py`. If the code changes, the code wins; update this file.

## 1. The figures

| File (`annot/figures/<ds>.annot.*`) | Made by | Layout | Cells | Embedding |
|---|---|---|---|---|
| `figure0_authorAnnotation.png` | RUN 1, after clustering | 1 row: author UMAP (if in 0raw), unintegrated, integrated; coloured by `celltype.author` in lineage-family colours (section 2, Figure 0) | all after QC | `X_umap_author`, `X_umap`, `X_umap_harmony` |
| `figure1_unintegrated.png` | RUN 2 | 2 x 3 panels: `UMAP_COLORS` = annotL2, clustR3, patient, batch, sex, ethnicity | all cells, **including** cells removed by an earlier RUN 2 (`with_removed`) | `X_umap` |
| `figure2_integrated.png` | RUN 2 | same panels as figure 1 | same as figure 1 | `X_umap_harmony` |
| `figure3_final.png` | RUN 2, after `removeLowQual` | 2 x 2: `FIG3_COLORS` = annotL1, annotL2; row 1 unintegrated, row 2 integrated | final object (lowQual/doublet removed) | both |
| `dotplot_clustR3.png`, `dotplot_final*.png` | RUN 1 / RUN 2 | marker dotplot | | |
| `qc_histograms.pdf` | RUN 1 | QC metrics with the cutoffs | | |

Figure 0 is skipped when the dataset has no author cell types. It uses the author UMAP only if `0raw.h5ad` carries
`obsm['X_umap']` from the raw file (renamed `X_umap_author`); otherwise it falls back to the Harmony UMAP (logged).

Panels with one value only, or a column missing from obs, are skipped (logged as "Not plotted").
Figure titles: `<name>: N cells`; figure 1 `unintegrated`; figure 2 `integrated (Harmony on <INTEGRATE_BY>)`;
figure 3 `<ds> final (lowQual/doublet removed)`, panel titles `unintegrated: <col>` / `integrated (Harmony on <INTEGRATE_BY>): <col>`.
The patient panel is titled `patient (N patients)`.

## 2. How the UMAP is drawn (`plot_umaps`)

- **Dots**: `sc.pl.embedding(... size=TEXTFS)` with `TEXTFS = 20`, no frame/axes, square panels (`set_box_aspect(1)`), saved at dpi 100.
  Font sizes: legend 20, labels 20, panel title 28, figure title 40 bold.
- **Drawing order** (so the dots do not hide each other):
  - `patient`, `batch`, `sex`, `ethnicity` (`SHUFFLE_COLS`): cells shuffled with seed 0.
  - labelled columns (annotL1 / annotL2 / author): plotted as they are.
  - any other column (e.g. clustR3): the commonest category is drawn first, the rarest on top.
- **Colours**:
  - annotL1 / annotL2: one base colour per L1 (`L1_COLORS`: LymBC `#2171b5`, LymT4 `#238b45`, LymT8 `#cb181d`, LymTn `#6a51a3`,
    LymNK `#e6550d`, MyeMn `#8c510a`, MyeDC `#c51b7d`, Other `#525252`). The L2 types inside an L1 are shades of it: the first
    (natural order, e.g. LymT41, LymT42, ...) is the lightest, the last the darkest. L1 comes from `pbmcMarkers.csv`, else from the label prefix.
    lowQual / doublet = grey `#d9d9d9`.
  - sex: F `#ff69b4` (pink), M `#000080` (navy), U grey. Healthy / control categories in ordinal columns (subtype, severity,
    timepoint, ...) are grey `#bdbdbd`, the others run along a blue-to-red ramp in numeric order.
  - everything else: scanpy default palette; more than 102 categories cycle `default_102`.
- **Straight lines and black dots (the labels)**, `_repel_labels`, for labelled columns (annotL1, annotL2, author):
  - one anchor per label = the cell closest to the median position of that label's cells;
  - a black dot (`s = 25`) on the anchor, and a straight grey line (`#444444`, lw 1.2) from it to the label;
  - labels stack in a column on the left or the right margin: left of the UMAP centre goes left, otherwise right; each side is sorted
    by anchor height and pushed apart so labels never overlap (minimum step from the font size);
  - the label is bold, in the label colour (darkened when the colour is too light to read);
  - the axes are made square and widened so the labels fit; a legend is also drawn for labelled columns (up to 60 categories).
  - `centered=(col,)` (used by the subcluster figures): no lines, the label sits on the anchor, bold black with a white outline.
- **Legends**: for every column with at most 60 categories (`LEGEND_MAX`), labelled columns included; more get no legend. Columns fit the
  panel height, at most 4. batch, sex and ethnicity entries read `F (nPatient = 80)`.
- **Layout**: figure height = 22 inches per row; column gaps are measured from the label and legend widths, so nothing overlaps.

All constants are at the top of `plot_umaps`' section of `cellPipe.py` (`LEGENDFS, TEXTFS, TITLE_FS`, `SUPTITLE_FS`, `L1_COLORS`,
`SEX_COLORS`, `SHUFFLE_COLS`, `LEGEND_MAX`, `LEGEND_MAX_COLS`, `PALETTE_MANY`). Change them there, not per dataset.

Draw a single custom panel in the same style (this is how `umap_L2_noASDC.png` was made):

```python
plot = sc.AnnData(obs=adata.obs[["annotL2_atlas"]].copy())
plot.obsm["X_umap_harmony"] = adata.obsm["X_umap_harmony"]
cp.plot_umaps(plot, [("X_umap_harmony", "annotL2_atlas", "integrated (Harmony on patient): annotL2_atlas")],
              "out.png", "My title", ncol=1, labelled=("annotL2_atlas", "annotL1_atlas"))
```
(`labelled` lists the columns that get the L1-shaded colours and the line-and-dot labels; the panel tuple is `(obsm key, obs column, panel title)`.)

### Figure 0 (author annotation) style

`plot_author_annotation` draws `celltype.author` like annotL2, so author labels (any vocabulary, e.g. 63 types) are readable:
- **Lineage-family colours**: each author label is assigned an L1 family by name (`author_l1`, patterns in `AUTHOR_L1_PATTERNS`, first match wins):
  `gd` -> LymTn; `NK`/`ILC` -> LymNK; progenitor / `HSC` / platelet / RBC -> Other; `Treg`, `Th<n>`, `CD4`, other `T_` -> LymT4;
  `CD8`, `MAIT` -> LymT8; `B_`, `Plasma` -> LymBC; `Mono`, `Macro`, `Neutro` -> MyeMn; `DC`, `cDC`, `pDC` -> MyeDC; no match -> Other.
  Within a family the labels are shades of the `L1_COLORS` base colour (natural sort order, lightest first), via `annot_palette(..., l1_map=...)`.
  Related types therefore look alike (all NK orange, all B blue, ...). Add a pattern to `AUTHOR_L1_PATTERNS` if a dataset's names fall in the wrong family.
- **Labels in the dot colour, anchored at the median**: black dot on the cell closest to the median of each type, grey straight line to a label on the
  left / right margin, label bold in its type's colour (same rule as annotL2). Never black labels over coloured dots.
- A labelled column whose labels are not in any palette (any other column passed in `labelled`) is coloured with the scanpy default
  (`default_20` / `default_28` / `default_102`) and its labels take those same colours.
- Not centred inline: 60+ labels written on top of the cells overlap in the T / NK / B blobs (`centered=` stays for cluster numbers).

## 3. Recreate figures 0-3 for a new dataset

The figures need no separate script: they come out of `<ds>.annot.py`, which is made from `annot.template.py`.
Full steps: `new-dataset.md` and `SKILL.md` (same folder). In short:

1. Folders `<collection>/<ds>/{rawData,0raw,annot/figures}`; copy `0raw.template.py` and `annot.template.py` to
   `0raw/<ds>.0raw.py` and `annot/<ds>.annot.py`, fill the four path placeholders.
2. `0raw.py`: load counts + metadata, write the 10 standard obs columns (sample, patient, disease, subtype, timepoint, age, sex, tissue,
   batch, ethnicity), `celltype.author` if the dataset has author labels (figure 0), and the author PCA/UMAP under `obsm['X_pca']` /
   `['X_umap']` if the raw file has them (so figure 0 uses the author UMAP). Run it.
3. `annot.py` settings that decide the figures: `UMAP_COLORS`, `UMAP_EXTRA_ROW`, `FIG3_COLORS`, `INTEGRATE_BY`, `MARKERS`, `DOTPLOT_ORDER`, QC cutoffs.
   First run with `QC_ONLY = True` for the QC histograms, choose the cutoffs, then `QC_ONLY = False`.
4. RUN 1 (`RUN = 1, SUBCLUSTER = False`): Harmony, UMAP, Leiden, dotplot, **figure 0**.
5. Subcluster if needed (`SUBCLUSTER = True` + `SUBCLUSTER_RES`), fill `<ds>.claude.output.csv`.
6. RUN 2 (`RUN = 2`): **figures 1, 2**, remove lowQual/doublet, **figure 3**, final dotplot, copy to `datasets_processed/pbmc_<ds>.annot.h5ad`.
7. To redraw only the figures later: RUN 2 is repeatable on a final object (annotation is re-applied; nothing is removed twice).
   The removed cells are kept in `uns["removed_cells"]` so figures 1 / 2 keep showing them.

Per `CLAUDE.md`: the maintainer runs every step; Claude edits scripts and suggests the command.

Atlas difference: the Healthy-core atlas uses `dataset` instead of `batch` in `UMAP_COLORS`, the labels `annotL2_atlas` / `annotL1_atlas`,
and `INTEGRATE_BY = "patient"`.
