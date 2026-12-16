---
name: run1_annot_claudeLabel
description: Fill a dataset's claude.output.csv with cell type labels, confidence and evidence from the marker tables. Use when clusters are ready to annotate, when relabelling a cluster, when re-annotating after a subclustering pass, or when asked what a cluster is.
---

# run1_annot_claudeLabel: fill `claude.output.csv`

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
[pipeline-basics.md](../../shared/pipeline-basics.md) for the standing rules, and
**[annotation.md](../../shared/annotation.md) in full before labelling anything** — it holds the
marker rules, the confidence rubric and the position check.

## The user runs the pipeline, never Claude

This skill runs nothing at all. It reads tables and writes one CSV. The user runs RUN 2 afterwards.

## Precondition

`<ds>.claude.geneexp.csv`, `<ds>.claude.markers.csv` and `<ds>.claude.output.csv` all exist in
`annot/`.

If the output template is missing, RUN 1 has not finished — say so and point at
`run1_annot_harmony`. If the cluster ids in the tables and the template disagree, say so and stop:
that is a sign a subclustering pass ran after the template was filled.

## What it writes

`annot/<ds>.claude.output.csv`, and nothing else. Five columns per cluster:

| Column | What goes in it |
|---|---|
| `celltype` | a label from the dataset's `MARKERS` vocabulary, or `lowQual` / `doublet` |
| `L1` | its lineage group |
| `confidence` | `high`, `medium` or `low`, by the rubric in annotation.md |
| `flag` | anything the user should look at |
| `evidence` | the positives and one negative, as % of cells |

Genes and labels come only from the dataset's marker file. **Never edit the marker file**: if a
cluster fits no label, keep the closest one at low confidence and report the genes to the user.

## It may be invoked twice

Once for the clusters that will not be split, and again after a subclustering pass for the new
`clustR3sub` rows. On the second pass, replace the rows of the split clusters with their new
subcluster rows and **keep the rows already annotated** — do not redo work the user has reviewed.

## This skill does not touch the settings

The pipeline settings belong to the other skills; this one only labels. Changing a resolution is
`run1_annot_subcluster`'s job.

## Relabelling needs RUN 2 only

Changing a label is this skill plus `run2_annot_UMAP` — **RUN 2 only, never RUN 1**. RUN 2 keeps the
removed cells in `uns['removed_cells']`, so figures 1 and 2 redraw with every cell. Re-running RUN 1
would recompute the clustering for nothing and cost hours.

## Before the user runs RUN 2

Show a per-cluster summary: the label, the confidence, the evidence, and every cluster you were
unsure about. The user corrects what they disagree with, or asks you to. The position check against
`markers/umap-reference/` lowers confidence on a mismatch and never overrides clear marker evidence
— the rules are in [annotation.md](../../shared/annotation.md).

The stage is done when no row is blank. Then: `run2_annot_UMAP`.

## Reporting

A label you change on a cluster that already had one is reported as `name: old -> new`, so a relabel
is as visible as a settings change:

```
cluster 11  celltype: old -> new   (NK -> NKT, user: CD3E 44% is too high for NK)
```

Otherwise: what you wrote, and what you want looked at:

```
claude.output.csv: 24 of 24 rows filled
cluster 6_0  CD4 T naive     high    CCR7 88%, SELL 81%, CD8A 3%
cluster 6_1  CD8 T effector  high    GZMB 74%, CD8A 69%, CCR7 6%
cluster 14   lowQual         medium  nGene 412 median, pctMT 19% - flagged
cluster 19   pDC             low     LILRA4 31% only; fits no other label - please check
```

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. Record how many rows were filled, any
cluster left at low confidence, and every label the user changed.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Raw counts and seeds

Labelling reads the marker tables; it does not touch the object. `.X` holds raw counts throughout,
and no skill writes normalised values into `.X`. Never change a seed unless the user asks.
