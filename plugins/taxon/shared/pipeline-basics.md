# Pipeline basics

Shared by every `taxon` skill. The brackets `<pipeline_dir>`, `<datasets_root>` and `<PY>` mean the
three configured values; each skill's own `SKILL.md` states them. **Never echo a bracket back to the
user inside a command** — substitute the real path.

## The two scripts

| Script | Does | Main output |
|---|---|---|
| `0raw/<ds>.0raw.py` | load raw counts, sample + cell metadata, batch, drop `DROP_SAMPLES` and incomplete samples, keep the author PCA / UMAP in `obsm` if the raw file has them. **No QC.** | `<ds>.0raw.h5ad`, `<ds>.0raw.sample.csv`, `.patient.csv` |
| `annot/<ds>.annot.py` | `RUN = 1`: gene QC + cell QC -> Harmony -> Leiden (`SUBCLUSTER = False`), or subcluster chosen clusters of the saved object (`SUBCLUSTER = True`). `RUN = 2`: annotate -> remove lowQual/doublet -> final figures | `<ds>.annot.h5ad` (overwritten by RUN 2), `<ds>.annot.sample.csv`, `.patient.csv` |

Every setting lives in the boxed **USER INPUT** block at the top of each script. Edit only there.

`annot.py` USER INPUT, with the skill that owns each:

| Setting | Owner |
|---|---|
| `RUN` | whichever skill hands over that run |
| `QC_ONLY`, `minCount`, `maxCount`, `minGene`, `maxGene`, `minPctMT`, `maxPctMT` | `run1_QC` |
| `MARKERS`, `DOTPLOT_ORDER`, `N_THREADS` | `run1_QC`, which creates the file |
| `L2_COL`, `L1_COL`, `CONF_COL`, `FLAG_COL` | `run1_QC`, which creates the file. The defaults `annotL2` / `annotL1` are right for every PBMC dataset; an atlas whose input already carries those column names needs different ones. |
| `INTEGRATE_BY`, `RES` | `run1_annot_harmony` |
| `SUBCLUSTER`, `SUBCLUSTER_RES` | `run1_annot_subcluster` |
| `UMAP_COLORS`, `UMAP_EXTRA_ROW`, `FIG3_COLORS` | `run2_annot_UMAP` |

No skill changes a setting another skill owns.

## Running and watching a job

The whole script runs each time; `RUN` picks the block. Run a script as a file, never by pasting it
into a Python prompt:

```
<PY> <datasets_root>/<collection>/<ds>/0raw/<ds>.0raw.py
<PY> <datasets_root>/<collection>/<ds>/annot/<ds>.annot.py
```

The long runs go in the background. Check `free -g` first on this shared machine:

```
cd <datasets_root>/<collection>/<ds>/annot && nohup <PY> <ds>.annot.py > <ds>.annot.nohup.out 2>&1 &
echo $!          # record this PID
```

- Progress: `tail -f <ds>.annot.pipeline_log.txt`, appended each run; each run starts with
  `===== RUN n =====`.
- Errors: `tail -50 <ds>.annot.nohup.out`.
- Still running: `ps -u $(whoami)` and the PID. Never `pkill -f`, never `killall`, never signal a
  process you did not start.
- RUN 1 on ~530k cells spends most of its time in Harmony and the two UMAPs.

Full etiquette for this shared machine: [server-rules.md](server-rules.md).

## Reproducibility

Every random step is seeded in `cellPipe.py`: PCA and Harmony at 0, neighbours, UMAP, Leiden and the
marker-table subsampling at 42, the figure point shuffle at a fixed constant, the subcluster
stability check at a fixed triple. **Never change a seed unless the user asks**, and never add a
single `SEED` setting: the two values differ by design, and collapsing them would change the results
of every existing dataset.

Runs are reproducible at a fixed `N_THREADS`. A different thread count can change the order of
parallel sums, so two runs with identical seeds may differ in the last digits.

## `.X` is raw counts, always

`0raw.py` ends with `cp.check_raw_output`, `annot.py` RUN 1 calls it again after cell QC, and
`cp.umapHarmony` builds a separate normalised object rather than touching `.X`. RUN 2 asserts it
again before the final write.

**No skill writes, suggests or accepts normalised values in `.X`**, at any stage, in any script it
edits. Normalised data belongs in a layer or a temporary object.

## Before pipeline work: check the clone

```
git -C <pipeline_dir> fetch --quiet
git -C <pipeline_dir> status -sb
```

**The fetch is required.** On its own, `status` compares HEAD with a cached `origin/...` ref, so a
clone that has never fetched reports no divergence however far `origin` has moved. Fetching changes
no file in the working tree. Say so when the clone is behind `origin` or has uncommitted changes,
and **never pull on the user's behalf**.

One dataset should be produced by one `cellPipe` commit — every log records it — so finish the
current dataset and pull between datasets. If a pull already happened mid-dataset, say plainly which
applies: re-run from RUN 1, or accept that the logs name two commits.

Updating the clone does **not** update the skills. The install copies them, keyed by version:

```
git -C <pipeline_dir> pull                 # code, markers, templates: live immediately
claude plugin marketplace update oylab     # re-read the marketplace
claude plugin update taxon@oylab           # re-copy the skills, then restart Claude Code
```

## Changing `cellPipe.py`

It serves every dataset. Keep existing defaults and signatures, add options instead; test on small
synthetic AnnData, never on real data; ask before committing.

## The changelog

Log every change to `cellPipe.py`, `markers/`, `templates/` or a skill in
`<pipeline_dir>/CHANGELOG.md`: a line under today's date, newest first, saying what changed, any
edit dataset scripts need, and the commit hash. Read it only when asked what changed, or when a
dataset script seems out of date.

**A change under `plugins/taxon/` also needs a `version` bump** in
`plugins/taxon/.claude-plugin/plugin.json`, or no installed copy ever receives it.
