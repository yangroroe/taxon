---
name: query
description: Explain the PBMC pipeline workflow and judge whether a request is possible for a dataset in its current state. Use when asked how the pipeline works, which stage comes next, which skill does a job, whether a figure or a change can be redone without rerunning, or whether a job is still running.
---

# query: how the pipeline works, and what is possible now

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before watching any job, and
[pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## This skill changes no file, ever

Claude does not run any part of the pipeline here. This skill reads, explains and judges: it does
not edit a script, a template or a CSV. When the answer is "yes, do X", it names the skill that does
X and stops there. Reading files read-only and `py_compile` are always allowed; they run nothing and change nothing.

## Precondition

None. It answers with whatever exists. For a question about a particular dataset it reads that
dataset's state first; for a general question about the workflow it does not need one.

## The whole run at a glance

```
raw files
  -> run0_setup           folders, and rawData/<ds>.rawData.py if the files are not one h5ad
  -> run0_cleanH5ad       0raw.py  ->  0raw.h5ad
  -> run1_QC              QC_ONLY = True  ->  qc_histograms.pdf, choose the cutoffs
  -> run1_annot_harmony   QC_ONLY = False ->  annot.h5ad clustered, claude tables      (hours)
  -> run1_annot_subcluster  optional: split clusters that are clearly mixed            (minutes)
  -> run1_annot_claudeLabel fill claude.output.csv
  -> run2_annot_UMAP      RUN = 2  ->  final annot.h5ad, figures 1-3, dotplot_final
  -> summary              what was done to this dataset
```

## Settings per stage

| Stage | Skill | `RUN` | `QC_ONLY` | `SUBCLUSTER` | Also |
|---|---|---|---|---|---|
| collate | `run0_cleanH5ad` | - | - | - | `RAW_FILE`, `DROP_SAMPLES` in 0raw.py |
| QC check | `run1_QC` | 1 | `True` | `False` | cutoffs may stay `None` |
| cluster | `run1_annot_harmony` | 1 | `False` | `False` | cutoffs set, `INTEGRATE_BY`, `RES` |
| subcluster | `run1_annot_subcluster` | 1 | `False` | `True` | `SUBCLUSTER_RES` |
| label | `run1_annot_claudeLabel` | - | - | - | nothing is run; the CSV is edited |
| finalise | `run2_annot_UMAP` | 2 | `False` | ignored | template fully filled |

## Judging whether a request is possible

**Read the dataset's current state before answering** — the pipeline logs, which outputs exist, and
the object's `obs` read-only. An answer given from the workflow alone can be confidently wrong about
this particular dataset.

Then say plainly: possible as asked, possible another way, or not possible without redoing a stage.
Never imply a rerun is cheap when it is the hours-long one.

### The case that decides this skill: lowQual cells in figures 1 and 2

A user asks to redraw figures 1 and 2 with the lowQual cells shown. **Two cases, and they give
opposite answers — find out which one it is before replying.**

- **The cells were removed by RUN 2 annotation.** They are still there: RUN 2 keeps their labels and
  UMAP positions in `uns['removed_cells']`, and `cp.with_removed` plots them again. Running RUN 2
  once more is enough — `run2_annot_UMAP`, minutes, no reclustering.
- **The cells were dropped at cell QC in RUN 1.** They are not in the object at all. No figure can
  show them, because nothing was kept. The only route is to loosen the cutoffs in `run1_QC` and rerun
  from there, which means Harmony and the UMAPs again — hours — and a new clustering, so the labels
  must be redone too.

Tell the two apart by reading the log: cell QC reports how many cells each cutoff removed, and the
RUN 2 block reports the lowQual and doublet removal separately. Say which one applies, and what it
costs, before the user starts anything.

## Is my job still running?

Read the pipeline log and the user's own processes, using the commands in
[pipeline-basics.md](../../shared/pipeline-basics.md): `tail -f` the log for progress, `tail -50`
the `nohup.out` for an error, `ps -u $(whoami)` with the recorded PID. Never signal a process you
did not start.

Say which RUN it is in, what it has finished, and what is still ahead of it.

## Other questions

- **How do I install this?** `README.md` in the repository, and
  [install.md](../../shared/install.md).
- **Which skill does X?** The table above.
- **What changed recently?** `CHANGELOG.md`.
- **How is a cluster annotated?** [annotation.md](../../shared/annotation.md).
- **How are the figures drawn?** [figures.md](../../shared/figures.md).

## Reporting

Answer, reason, then the skill to invoke. If a setting would have to change, name it as
`name: old -> new` so the user sees the size of the change before agreeing to it.

## Logging

This skill changes nothing, so it adds no line of its own to the decisions log at
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. When a question leads to a decision,
the skill that carries it out records it, per [logging.md](../../shared/logging.md).

It does read that log when answering what has been done so far. If the log cannot be written by the
skill that acts next, that skill says so plainly rather than letting the gap pass unexplained.

## Raw counts and seeds

`.X` holds raw counts at every stage; if a question implies putting normalised values there, say
that is not how the pipeline works. Never change a seed unless the user asks, and say that a changed
seed makes old results stop reproducing.
