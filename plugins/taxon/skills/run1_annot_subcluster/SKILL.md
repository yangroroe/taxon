---
name: run1_annot_subcluster
description: Judge whether a dataset's clusters need splitting and set the subcluster resolutions. Use when RUN 1 clustering is done and clusters look mixed, when asked whether subclustering is worth it, when choosing a resolution per cluster, or when checking whether a subclustering pass came out clean.
---

# run1_annot_subcluster: split mixed clusters — an optional stage

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run `<ds>.annot.py` on real data. Set the resolutions, say what changed, give the
command. Offer to run it; run it only if the user then says yes.

Reading files read-only and `py_compile` are always allowed; they run nothing and change nothing.

## This stage is optional

After `run1_annot_harmony` the dataset is clustered and can go straight to
`run1_annot_claudeLabel`. Subclustering is not a step everyone must take. This skill exists to
answer one question honestly: **is splitting worth it here?**

A pass costs minutes and is repeatable. What it costs later is the thing to weigh: changing a
resolution after labelling has started means deleting `<ds>.claude.output.csv` and labelling again.

## Precondition

`annot/<ds>.annot.h5ad`, `<ds>.claude.geneexp.csv` and `<ds>.claude.markers.csv` all exist.

**Check the pipeline log before reading any of them**, because the files alone cannot tell you
which of three states the dataset is in. Read the end of `annot/<ds>.annot.pipeline_log.txt`:

| Last entry | State | What to do |
|---|---|---|
| a completed RUN 1 | ready | go on |
| `RUN 2 done` | **already final** | the saved `annot.h5ad` is the final object and `subclustNmarkers` refuses it. Say so: subclustering now means redoing RUN 1 with `SUBCLUSTER = False` first, which is the hours-long run |
| anything else | still running, or it failed | `annot.h5ad` may be absent or half-written and the claude tables may be from the previous run. Give `tail -f` on the log and stop |

Never read a half-written object, and never treat a finished dataset as a running one — the user
would sit watching a log that will never move.

## Two modes, and say which one you are in

**Before a pass** — the clustR3 tables and dotplot exist, no `clustR3sub` yet. Propose the splits.

**After a pass** — `clustR3sub` tables and `dotplot_clustR3sub.png` exist. Judge the result: read
`<ds>.claude.merge_candidates.csv` and `<ds>.claude.sibling_markers.csv` with the subcluster tables,
and say whether each split is clean, whether any pair should be merged back, and whether a
resolution needs changing.

## The verdict for each cluster

One of three. State which, with the evidence.

| Verdict | When | What to say |
|---|---|---|
| **Recommend** | the cluster **clearly** holds two cell types of the marker file — both lineages high in the dotplot and in `<gene>_pct`, the minority above ~10% | split it, at this resolution, with the genes that show it |
| **Not needed** | a little contamination, but the cluster's own markers read correctly | splitting is probably not worth it here — **and say the user may still split it if they want** |
| **No** | clean | nothing to do |

**Recommend only on clearly mixed evidence.** A cluster with a few stray cells of another lineage,
whose own markers are right, does not need splitting: the label will be correct either way, and the
pass plus re-labelling costs more than it returns. Say that plainly rather than proposing a split to
look thorough. The user decides; this skill informs.

## Setting the resolutions

`SUBCLUSTER = True` and `SUBCLUSTER_RES`, a resolution per cluster. `RUN` stays `1`.

```python
SUBCLUSTER_RES = {"6": 0.8, "8": 0.5}
```

- **0.8** — the default, for a cluster clearly holding two or more types
- **0.5** — small clusters, or ones that are mostly uniform with one minority population
- **0.3** — when only a light split is wanted and over-splitting would be worse than none

Give the reason for each value, not just the number.

## Changing a resolution afterwards

Edit the entry and run again — but **delete `<ds>.claude.output.csv` first**. The script keeps a
template that already holds cell types, and its cluster ids would no longer match the new
subclusters.

**Say what this costs before the user does it:** any labelling already done is thrown away and has
to be done again. If several clusters are labelled already, it is often cheaper to accept the
current split.

## This skill does not label

It edits `annot.py` and nothing else: it never writes `<ds>.claude.output.csv`. The template belongs
to `run1_annot_claudeLabel`, which is invoked deliberately, after the splits are settled.

## Reporting

Every setting you touch, as `name: old -> new`, with the per-cluster verdict:

```
SUBCLUSTER: False -> True
SUBCLUSTER_RES: {} -> {"6": 0.8, "8": 0.5}
cluster 6  recommend  0.8  CD3E+ and LYZ+ both high, 38% minority
cluster 8  recommend  0.5  small (1,204 cells), one NK minority at 14%
cluster 11 not needed       3% CD14+ contamination, its own markers read clean - split it if you want
```

When no cluster is worth splitting, say so and point at `run1_annot_claudeLabel`.

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. Record a recommendation the user
declined, and one they took against advice — it explains a later result.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Raw counts and seeds

`.X` holds raw counts and subclustering does not change that. Never write, suggest or accept
normalised values in `.X`.

Subclustering uses seed 42 for neighbours and Leiden, and a fixed triple for the stability check.
**Never change a seed unless the user asks**: the same resolution would stop reproducing.
