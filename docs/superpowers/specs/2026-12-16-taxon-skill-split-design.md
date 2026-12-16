# Splitting the pbmc-pipeline skill into nine stage skills — design

**Date:** 2026-12-16
**Status:** awaiting approval
**Repository:** `taxon` (plugin `taxon`, marketplace `yylim`)

---

## 1. Intent

Today the `taxon` plugin carries one skill, `pbmc-pipeline`, covering the whole workflow from raw
files to the final annotated object. Claude chooses which part of it applies.

The user wants to choose instead. Each stage of the workflow becomes a skill with its own name, so
`/taxon:run1_QC` does the QC stage and nothing else. Nine skills, after the user added `summary`
(12.4). The reason is control: at any moment the user
knows which stage they are in, and invokes exactly that one.

A second intent sits behind `/taxon:query`: it answers "can I do X?" by reading the
dataset's actual state, so an impossible request is refused with a reason instead of attempted.

## 2. Goals

- Nine skills, each separately invocable by name, each covering one stage.
- Every skill reports, in plain words, each setting it changed (old value -> new value) and the exact
  command the user runs next.
- Every skill checks that the previous stage's output exists before doing anything, and says which
  stage the user is actually in when it does not.
- The rules that apply to all stages exist in exactly one file each.
- No change to `cellPipe.py` or `markers/`. **Two changes to `templates/annot.template.py`**: the
  final object is checked for raw counts before it is written (12.6), and the seeds in use are logged
  at the start of every run (12.9). Otherwise a documentation restructure.
- Every skill appends what it did to a per-dataset decisions log, and `summary` reads it (12.5).
- `README.md` and `CLAUDE.md` are in scope: seven lines name the deleted skill folder, and `README.md`
  states the update story that was proved wrong on 2026-12-16 (see 11.2).

## 3. Non-goals

- Changing the pipeline's behaviour, outputs or settings. One file name changes: the raw-conversion
  script (11.6). No dataset on disk has one, so nothing breaks.
- Automating the runs. Claude still never runs any part of the pipeline.
- Replacing `workflow-prompts.md` with nothing: its map and settings table move into `query`.

## 4. Anti-goals

Things that would make this a failure even if it technically works:

- **Rule drift.** The same rule written in two skills, then changed in one. This is the failure the
  shared folder exists to prevent, and the reason approach C was rejected.
- **A stage skill that runs the pipeline.** The "Claude never runs the pipeline" rule must survive
  into all nine skills. A split that loses it in one skill is worse than no split.
- **A skill that acts on the wrong stage's data**, for example setting subcluster resolutions when
  RUN 1 clustering has not happened yet.
- **Silent setting changes.** A skill that edits `annot.py` without telling the user what it changed.

## 5. Constraints

Verified in this session, not assumed:

1. **`${user_config.*}` is substituted in `SKILL.md` only.** In a reference page it renders literally.
   So each of the nine `SKILL.md` files carries the three configured paths itself, and shared pages
   use the bracket convention (`<pipeline_dir>`, `<datasets_root>`, `<PY>`) with each `SKILL.md`
   saying what the brackets mean.
2. **Plugin skills are invocable as `/<plugin>:<skill>`.** The superpowers plugin ships skills with no
   `commands/` folder and they are invoked that way.
3. **Non-skill folders survive installation.** The installed copy of superpowers contains `docs/`,
   `scripts/` and `assets/`, so `plugins/taxon/shared/` is copied with the plugin.
4. **Cross-skill relative links work in a shipped plugin.** Superpowers uses
   `../requesting-code-review/code-reviewer.md` and `../using-superpowers/references/`.
5. **Installed plugins are copies keyed by version.** Any change under `plugins/taxon/` needs a
   `version` bump in `plugin.json`, or no one receives it.
6. **`claude plugin validate` is lenient about skill names.** It passed `run0_setup`,
   `run1_annot_claudeLabel`, and a skill whose `name:` did not match its folder. Validation is
   therefore not evidence that a name works; see Risks.

## 6. Approaches considered

**A. Nine skills, shared pages in `plugins/taxon/shared/` — chosen.** (Eight when chosen; `summary`
was added afterwards.)
Each `SKILL.md` holds its own stage and links shared pages for rules that apply to several stages.
`pbmc-pipeline` is deleted and `/taxon:query` becomes the overview. Costs about 500 tokens of
always-on descriptions against 200 today.

**B. The same set, keeping `pbmc-pipeline` as an extra overview skill.**
Rejected: it duplicates every rule in a second place, and two copies drift. It also keeps the thing
the split is meant to replace. The one real argument for it — a single place explaining the whole
pipeline — is `query`'s job, which it does better by reading the dataset's state.

**C. Fully self-contained skills, no shared folder.**
Rejected: `annotation.md` would be copied into three skills, so the next change to the confidence
rubric has to land in three places.

## 7. The design

### 7.1 Layout

```
plugins/taxon/
  .claude-plugin/plugin.json          version bumped on every change here
  shared/
    pipeline-basics.md                the two scripts, the USER INPUT block, how to run, clone check
    annotation.md                     marker rules, confidence rubric, position check (moved as is)
    figures.md                        figures 0-3 and UMAP style (moved as is)
    server-rules.md                   shared-machine etiquette (moved as is)
    install.md                        installing and updating the plugin (from setup.md)
                                      no skill owns install: see 11.1
    logging.md                        the decisions log: path, format, what each skill writes (12.5)
  scripts/check_install.sh            moved out of the skill folder (11.1)
  skills/
    run0_setup/SKILL.md
    run0_cleanH5ad/SKILL.md
    run1_QC/SKILL.md
    run1_annot_harmony/SKILL.md
    run1_annot_subcluster/SKILL.md
    run1_annot_claudeLabel/SKILL.md
    run2_annot_UMAP/SKILL.md
    query/SKILL.md
    summary/SKILL.md
```

`skills/pbmc-pipeline/` is deleted. `shared/logging.md` holds the decisions-log format (12.5). Its `new-dataset.md` is absorbed into `run0_setup` and
`run0_cleanH5ad`; its `workflow-prompts.md` is absorbed into `query`; its `setup.md` becomes
`shared/install.md`.

**Folder name and `name:` are identical in all nine.** Validation does not enforce this, and the
discovery rule is not documented, so matching them removes the question.

### 7.2 Rules every SKILL.md carries

Written into each of the nine, not linked, because losing one of them in one skill is an anti-goal:

- **Claude never runs the pipeline.** Not `rawData.py`, not `0raw.py`, not `annot.py` at any setting,
  not a `cellPipe` function or a figure re-render on real data. Claude edits files, reads logs and
  tables, and says what to run. It may offer to start a run, and may start it only if the user then
  says yes; that yes covers that one run.
- **The three configured paths**, written with `${user_config.*}` so they are substituted.
- **The bracket convention**: `<pipeline_dir>`, `<datasets_root>` and `<PY>` in shared pages mean
  those configured values and are never echoed back to the user inside a command.
- **Report what changed**: every setting the skill edits, as `name: old -> new`, then the command.
- **Precondition check** first; when it fails, name the stage the user is actually in and the skill
  that covers it.
- A link to `../../shared/server-rules.md` before starting, watching or stopping any job.
- A link to `../../shared/pipeline-basics.md`, which carries the three rules that belong to no stage:
  how to watch a running job, how `cellPipe.py` may be changed, and the `CHANGELOG.md` rule (11.5, 11.7).
- **Append one line to the decisions log** for every action taken, per `../../shared/logging.md` (12.5).
- **`.X` is raw counts, always.** No skill may write, suggest or accept normalised values in `.X`,
  at any stage, in any script it edits (12.6).
- **Never change a seed unless the user asks.** Every random step is seeded already; altering one
  silently changes results that are otherwise reproducible (12.9).

### 7.3 The nine skills

Each entry gives: what invokes it, what it requires, what it does, what it changes, what it reports.

---

**1. `run0_setup` — folder structure and raw-to-h5ad conversion**

- *Requires*: nothing. This is the entry point for a new dataset.
- *Does*:
  - Checks whether `<datasets_root>/<collection>/<ds>/` already has `rawData/`, `0raw/`, `annot/`,
    `annot/figures/`. **Never deletes, moves or overwrites an existing file or folder.** An existing
    structure is reported and kept.
  - If the user has raw data outside this structure, recommends the structure and gives the `mkdir`
    commands. It does not move the user's files; it asks.
  - If the raw data is not already one h5ad (10x folders, several `.h5` files, csv/tsv matrices,
    loom, Seurat), writes `rawData/<ds>.rawData.py`, which combines the matrices and the metadata into
    one `rawData/<ds>.h5ad`. The original files are never modified.
  - Last step: checks that sample-level metadata exists covering the ten standard columns
    (`sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`). If any are
    missing, names which and asks the user to supply them.
- *Changes*: creates folders; writes `rawData/<ds>.rawData.py` when conversion is needed.
- *Reports*: the tree as it now stands, which folders were created and which already existed, the
  script written, the missing metadata columns, and the command to run.

---

**2. `run0_cleanH5ad` — write and settle `0raw.py`**

- *Requires*: the folder structure, and an input file in `rawData/`.
- *Does*: copies `templates/0raw.template.py` to `0raw/<ds>.0raw.py`, fills the `<ds>`,
  `<dataset_dir>` and `<pipeline_dir>` placeholders, sets `RAW_FILE`, and writes the three
  dataset-specific sections (load, sample metadata, cell metadata and batch). Sets `DROP_SAMPLES`
  when the user names samples to drop. Checks the script compiles.
- *Changes*: `RAW_FILE`, `DROP_SAMPLES`, sections 1-3.
- *Reports*: cells, genes and samples found by a read-only inspection; where `batch` comes from and
  why; whether counts are in `.X` or `.raw`; then the run command.
- *After the run*: asks the user to check `0raw/<ds>.0raw.sample.csv` and `.patient.csv`, and offers
  to read and summarise them. Confirms `Output contract: OK` in the log.

---

**3. `run1_QC` — QC histograms only**

- *Requires*: `0raw/<ds>.0raw.h5ad`.
- *Does*: writes `annot/<ds>.annot.py` from the template if it does not exist. Sets `RUN = 1`,
  `QC_ONLY = True`, `SUBCLUSTER = False`. On the first pass the six cutoffs stay `None`.
  After the run, reads this dataset's own distributions and proposes the six cutoffs; never reuses
  another dataset's values.
- *Changes*: `RUN`, `QC_ONLY`, `SUBCLUSTER`, and the six cutoffs when the user accepts them. When it
  creates `annot.py` it also sets the creation-time settings it owns: `MARKERS`, `DOTPLOT_ORDER` and
  `N_THREADS` (11.4).
- *Reports*: each changed setting as `name: old -> new`, then the run command. Tells the user to open
  `annot/figures/<ds>.annot.qc_histograms.pdf`, and that changing a cutoff means invoking this skill
  again, not the next one.

---

**4. `run1_annot_harmony` — cell QC, Harmony, clustering**

- *Requires*: the QC histograms exist and the cutoffs are set (not all `None`).
- *Does*: sets `QC_ONLY = False`, `SUBCLUSTER = False`, `RUN = 1`. Confirms `INTEGRATE_BY` and `RES`
  with the user, explaining that `"patient"` removes donor effects but is confounded with disease
  severity in disease cohorts, while `"batch"` keeps biology.
- *Defaults, with the flexibility to change them* (12.3). `INTEGRATE_BY = "patient"` is the default
  and the skill uses it without asking. It names the alternative in one line, so the user knows the
  choice exists, and changes it to `"batch"` when the user asks. `RES` and `N_THREADS` work the same
  way: template default unless the user says otherwise.
- *Changes*: `QC_ONLY`, `SUBCLUSTER`, `RUN`, and `INTEGRATE_BY` / `RES` / `N_THREADS` as chosen.
- *Reports*: each change as `name: old -> new`; that this is the long run (hours for ~1M cells);
  the `free -g` check; the `nohup` command and to record the PID.

---

**5. `run1_annot_subcluster` — find mixed clusters, set the resolutions (optional stage)**

**Subclustering is optional, and the skill must say so.** After `run1_annot_harmony` the dataset is
clustered and can go straight to `run1_annot_claudeLabel`. This skill is invoked when the user wants
to know whether splitting is worth it. Its verdict per cluster is one of three (12.2):

| Verdict | When | What it says |
|---|---|---|
| **Recommend** | the cluster clearly holds two cell types of the marker file — both lineages high in the dotplot and the gene-expression table | split it, at this resolution, for this reason |
| **Not needed** | a little contamination, but the cluster's own markers read correctly | splitting is probably not worth it here; say so plainly, and add that the user may still split it if they want |
| **No** | clean | nothing to do |

It never pushes a split the evidence does not support, and it never refuses one the user asks for.
With the recommendation it gives the cost: a subclustering pass is minutes and repeatable, but a
changed resolution means deleting `claude.output.csv` and labelling again.

- *Two modes, one skill* (11.3). **Before a pass** it proposes the splits; **after a pass** it judges
  them ("are the subclusters clean?"), reading the `clustR3sub` tables and dotplot plus
  `<ds>.claude.merge_candidates.csv` and `<ds>.claude.sibling_markers.csv`. It says which mode it is in.
- *Requires*: before a pass, `annot/<ds>.annot.h5ad`, `<ds>.claude.geneexp.csv`,
  `<ds>.claude.markers.csv`; after a pass, the `clustR3sub` tables.
- *Does*: reads the two tables and the `clustR3` dotplot, and lists the clusters that clearly hold two
  cell types of the marker file (minority above ~10%), with the evidence for each. Gives a
  ready-to-paste `SUBCLUSTER_RES`, with a resolution per cluster and the reason: **0.8** default,
  **0.5** for small or mostly uniform clusters, **0.3** where only a light split is wanted. Says
  plainly when no cluster needs splitting.
- *Changes*: `SUBCLUSTER = True` and `SUBCLUSTER_RES`; `RUN` stays 1.
- *Reports*: each change as `name: old -> new`, the per-cluster verdict with its reason, and the run
  command (minutes). When no cluster is worth splitting it says so and points at
  `run1_annot_claudeLabel`.
- *Carries the deletion rule*: to change a resolution and run again, `<ds>.claude.output.csv` must be
  deleted first, because a template that already holds cell types is kept and its cluster ids would no
  longer match. **The warning must say what this costs**: if the user has already labelled clusters,
  deleting the template throws that work away, and the labels have to be filled again afterwards.
- *Never fills the template.* Labelling is `run1_annot_claudeLabel`, by the user's decision (11.3).

---

**6. `run1_annot_claudeLabel` — fill `claude.output.csv`**

- *Requires*: the two claude tables, and `<ds>.claude.output.csv` present.
- *Does*: fills `celltype`, `L1`, `confidence`, `flag` and `evidence` for every row, by the rules in
  `../../shared/annotation.md`. Runs the position check against
  `markers/umap-reference/`. After a subclustering pass, replaces the rows of the split clusters with
  the new `clustR3sub` rows and keeps the rows already annotated.
- *Changes*: `<ds>.claude.output.csv` only. It never edits `annot.py` and never edits the marker file.
- *Reports*: a per-cluster summary with evidence and confidence before the user runs RUN 2; any
  cluster that fits no type, kept at low confidence with the genes named.
- *This is the relabel path*: changing a label needs this skill and then RUN 2, never RUN 1.

---

**7. `run2_annot_UMAP` — final object and figures**

- *Requires*: no blank row in `<ds>.claude.output.csv`.
- *Does*: sets `RUN = 2`. After the run, checks `figure3_final.png` against the reference neighbours
  and reads the log.
- *Changes*: `RUN`, and the figure settings it owns when the user asks for a different panel set:
  `UMAP_COLORS`, `UMAP_EXTRA_ROW`, `FIG3_COLORS` (11.4).
- *Reports*: the change, the run command, then what was produced: figures 1-3, `dotplot_final`,
  `<ds>.annot.sample.csv` / `.patient.csv`, and the rewritten `<ds>.annot.h5ad`.
- *Checks the final object* after the run, read-only: `.X` still holds raw counts (12.6). It reports
  the result either way.
- *Carries the removed-cells fact*: RUN 2 removes lowQual and doublet cells but keeps their labels and
  UMAP positions in `uns['removed_cells']`, so figures 1 and 2 still show them and a later RUN 2 plots
  them again.

---

**8. `query` — explain the workflow and judge a request**

- *Requires*: nothing. Changes no file, ever.
- *Does*:
  - Explains the whole workflow: the map and the settings table, moved from `workflow-prompts.md`.
  - Answers "can I do X?" by reading the dataset's current state — the logs, the object's `obs`,
    which outputs exist — before answering, and names the skill that does it.
  - **Judges whether the request is possible**, and says so when it is not. The worked example that
    defines this behaviour: a user asks to redraw figures 1 and 2 with lowQual cells included. If the
    cells were removed by RUN 2 annotation, this is possible, because they are kept in
    `uns['removed_cells']` — RUN 2 again is enough. If the cells were dropped at **cell QC in RUN 1**,
    they are not in the object at all, and the only route is to loosen the cutoffs and rerun from
    `run1_QC`. The skill must distinguish these two cases before answering.
  - Answers "is my job still running, and how far along is it?" from the log and the user's own
    processes, using `../../shared/pipeline-basics.md` (11.5).
  - Lets the user talk through a problem and decide which skill, if any, solves it.
- *Reports*: the answer, the reason, and the skill to invoke next.

**9. `summary` — what was done to this dataset**

- *Requires*: nothing beyond the logs that exist. Changes no file.
- *Does*: reads the two pipeline logs, the decisions log, `claude.output.csv` and the sample / patient
  CSVs, and writes one short account of the whole dataset (12.4).
- *Reports*, succinctly: how long each stage took (from the log timestamps); the six QC cutoffs as
  finally set; cells before and after QC; samples dropped, each with the reason — `DROP_SAMPLES` with
  the user's reason from the decisions log, and samples dropped as incomplete by the script;
  `INTEGRATE_BY` and `RES` and why; whether subclustering was done and at which resolutions;
  the annotation outcome with the confidence spread; the final cell, sample and patient counts; the
  seeds and `N_THREADS` each run used (12.9); and the `cellPipe` commit each run used.
- *Never guesses.* Anything not in a log or a file is reported as not recorded.

## 8. What is left to the builder

- The exact wording of each `description` line. They must be distinct enough that the right skill
  triggers from a plain request, and short, because all nine are loaded in every session.
- How much of `workflow-prompts.md` survives verbatim into `query` and how much is rewritten.
- Whether `shared/pipeline-basics.md` is one page or two; the design assumes one.
- The per-skill precondition commands (which file is tested, with what message on failure).
- Whether `scripts/check_docs.sh` needs a condition per skill, or one that walks `skills/*/SKILL.md`.
  The latter is expected.

## 9. Risks

- **Underscore names are unproven at the slash menu.** Validation is lenient and passed a deliberate
  mismatch, so it proves nothing. The first restart after installation is the real test. If the menu
  normalises the names, renaming the nine folders costs one version bump.
- **Nine descriptions are always on.** About 550 tokens against 200 today. Accepted.
- **Nine skills mean nine places a cross-cutting rule can be forgotten.** Mitigated by
  `scripts/check_docs.sh`: it should fail when a `SKILL.md` lacks the "never runs the pipeline" rule,
  the decisions-log rule, or the raw-counts rule.
- **The template change does not reach existing dataset scripts.** A script already generated keeps
  the old behaviour until it is regenerated, which is why `run2_annot_UMAP` also checks the saved
  object read-only (12.6).

## 10. Out of scope, noted

The workflow diagram's final box sends the annotated object to `datasets_processed/`. That step was
removed from the pipeline on 2026-12-15. The diagram needs that box removed; no skill should mention
a processed folder.

---

## 11. Builder check: the seven open questions and their answers

A fresh reviewer read the design as the engineer who would build it, with no one to ask. Seven
questions came back. All seven are settled here; each answer is a call made while writing, not
something the user decided, unless it says otherwise.

### 11.1 No skill owns installation; `check_install.sh` moves to `scripts/`

**Answer: installation belongs to `README.md` and `shared/install.md`, and to no skill.**

The decisive argument is that a skill cannot install the plugin that provides it. A colleague's first
install happens before `taxon` exists in their Claude Code, so `/taxon:install` could never be typed
at the moment it is needed. A ninth skill would be reachable only after it was useless.

`check_install.sh` therefore moves from the skill folder to `scripts/check_install.sh`. It is a
first-install check, so `setup.md`'s description of `scripts/` as "maintenance checks (not for
day-to-day use)" is amended with it. `README.md:47` changes to the new path.

`query` answers "how do I install this?" by pointing at `README.md`.

### 11.2 `README.md` is wrong about updates, and this is a real defect

**Answer: `setup.md` is right and `README.md` is wrong. The README is corrected as part of this work.**

This is not a judgement call. It was established on 2026-12-16 by reading
`~/.claude/plugins/installed_plugins.json` and comparing the installed copy with the working tree: the
install copies `plugins/taxon/` into `~/.claude/plugins/cache/yylim/taxon/<version>/`, the session
reads the skill from that copy, and `claude plugin update` compares version strings only. The
pre-review copy had been live for a day with seven of eight files stale.

`setup.md` was corrected that morning. **`README.md:53` was not, and still says "the plugin loads in
place from it".** It is the file a colleague reads first. No colleague has repository access yet, so
no one has been misled, but the line is wrong today.

Design constraint 5 stands. The README fix is part of this restructure, not a separate change.

Lines to repair outside `plugins/taxon/`: `README.md` 3, 47, 51, 53-55, 116, 126 and `CLAUDE.md` 5, 9.
`scripts/check_docs.sh` keeps scanning both files; its condition must follow the new skill paths.

### 11.3 The subcluster / label boundary

**Answer: the two acts are separate, because the user chose to separate them.**

`run1_annot_subcluster` proposes or judges splits and edits `annot.py` only. It never writes
`claude.output.csv`. `run1_annot_claudeLabel` writes `claude.output.csv` only and never edits
`annot.py`. This supersedes `workflow-prompts.md` Stage 2, where one stage did both without asking.

`claudeLabel` may be invoked twice in a dataset: once for the clusters that will not be split, once
after the subclustering pass for the new `clustR3sub` rows. Its "keeps the rows already annotated"
behaviour refers to that second invocation. Its next command is RUN 2 when no row is blank, and
`run1_annot_subcluster` otherwise.

`annotation.md`'s over-clustering check ("after a subclustering pass, before filling the template")
is consistent with this and needs no change.

The old Stage 3 question "are the subclusters clean?" becomes the second mode of
`run1_annot_subcluster`, not a ninth skill.

### 11.4 Every `annot.py` setting has exactly one owner

**Answer:**

| Setting | Owner |
|---|---|
| `RUN` | whichever skill is handing over that run |
| `QC_ONLY`, the six cutoffs | `run1_QC` |
| `SUBCLUSTER`, `SUBCLUSTER_RES` | `run1_annot_subcluster` |
| `INTEGRATE_BY`, `RES` | `run1_annot_harmony` |
| `MARKERS`, `DOTPLOT_ORDER`, `N_THREADS` | `run1_QC`, which creates the file |
| `UMAP_COLORS`, `UMAP_EXTRA_ROW`, `FIG3_COLORS` | `run2_annot_UMAP` |

Nothing in the USER INPUT block is unowned, so "report every setting you changed" can be met for all
of them. A non-PBMC tissue needs `MARKERS` and `DOTPLOT_ORDER`, which is why `run1_QC` owns them: it
is the skill that writes the file.

### 11.5 Watching a running job

**Answer: `shared/pipeline-basics.md` carries the instructions, every skill links it, and `query`'s
description also triggers on job status.**

The watch instructions (`tail -f` the pipeline log, `tail -50` the `nohup.out`, the PID, `free -g`,
`ps -u $(whoami)`) are written once. A stage skill that just handed over a run uses them for that run.
`query` uses them for "is it still going?" when the user is not in a stage.

This is also what makes the `server-rules.md` link in every skill real work rather than a formality.

### 11.6 The raw-conversion script is deliberately renamed

**Answer: yes, deliberate, following the user's own workflow diagram.**

`rawData/<ds>.rawData.py` producing `rawData/<ds>.h5ad`, replacing
`0raw/<ds>.make_rawData.py`. The diagram the user supplied names it `xxx.rawData.py`, and the script
now sits beside the inputs it must never modify, matching every other script in this pipeline, which
lives in the folder it writes to. No dataset on disk has such a script, so nothing breaks. The
non-goal in section 3 is amended to record this as the single exception.

### 11.7 The `cellPipe.py` and `CHANGELOG.md` rules survive

**Answer: they move to `shared/pipeline-basics.md`, which every skill links. They are not dropped.**

The reviewer was right that this was the only place the design removed a rule rather than moving it,
and that it would have been an oversight. The rules also live in `README.md` and `CLAUDE.md`, but
`CLAUDE.md` is loaded only when a session runs in the repository folder, and these sessions run in a
dataset folder. Dropping them from the plugin would mean the next `cellPipe.py` edit goes unlogged.

### 11.8 Correction to section 10

The reviewer checked and found no file in the repository mentions `datasets_processed/`. The only
live mentions of a processed folder are two lines in `workflow-prompts.md` describing the old install,
and they disappear with that page. Section 10 therefore needs no builder action: the stale box is in
the diagram image only, which is not in the repository.

---

## 12. Second round: the user's changes

Seven changes after reading section 11. All are the user's decisions unless marked as a call.

### 12.1 The conversion script keeps the name the diagram gives it

`rawData/<ds>.rawData.py`, writing `rawData/<ds>.h5ad`. The user confirmed this is the convention they
want, so section 11.6 stands, but its framing was wrong: the workflow diagram is the convention, and
`0raw/<ds>.make_rawData.py` in `workflow-prompts.md` was the deviation. No dataset on disk has either,
so nothing breaks. The non-goal in section 3 is amended accordingly.

### 12.2 Subclustering is optional, and the recommendation must be honest

Confirmed: `run1_annot_claudeLabel` is invoked deliberately, after clustering and, when it happens,
after subclustering.

**Subclustering is not a required stage.** After `run1_annot_harmony` the dataset is clustered and the
user may go straight to labelling. `run1_annot_subcluster` exists to answer "is splitting worth it
here?", and the three-verdict table in 7.3.5 is the answer's shape.

The rule the user set: **recommend a split only when the clusters look very mixed** on the gene
expression table and the marker dotplot. Where a cluster has a little contamination but its own
markers read correctly, say that splitting is probably not needed, and say in the same breath that the
user may still split it. The skill informs; the user decides. A skill that pushes splits to look
thorough costs the user a pass and a re-labelling for nothing.

The trade-off it must state: a pass is minutes and repeatable, but changing a resolution afterwards
means deleting `claude.output.csv` and labelling again.

### 12.3 `run1_annot_harmony`: integrate by patient by default, changeable on request

**Corrected after the user's second reading.** An earlier draft had the skill ask which key to use.
It does not ask. `INTEGRATE_BY = "patient"` is the default and the skill applies it.

What it does instead is name the alternative in one line, so the choice is visible without being a
question: `"patient"` removes donor effects but is confounded with disease severity in disease
cohorts, where `"batch"` (sequencing chip or pool) keeps that biology. If the user asks for `"batch"`,
the skill sets it and logs the change with the reason.

`RES` and `N_THREADS` follow the same rule: the template's value unless the user says otherwise.
The principle is that a default the user has already chosen should not be re-asked at every dataset,
but it must stay easy to override.

### 12.4 New skill: `summary`

A ninth skill. It reads what the pipeline and the other skills have recorded and writes one short
account of the dataset: time per stage, the cutoffs as finally set, samples dropped and why,
integration and clustering choices, whether subclustering happened, the annotation outcome, the final
counts, and the `cellPipe` commit of each run. Scope and output are in 7.3.9.

Two rules make it trustworthy: it changes no file, and it never guesses. Anything absent from a log
or a file is reported as not recorded, never inferred.

### 12.5 Every skill logs what it did

**My call on the mechanism**, since the user asked for logging "based on the logging script":

- **One decisions log per dataset**, at `<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`.
  It spans the stages, so `summary` reads one file rather than hunting through several.
- **Appended, never rewritten.** Same format `cp.setup_logger` produces, so the two kinds of log read
  alike: `YYYY-MM-DD HH:MM:SS - message`, one line per action, written with the shell's `date`.
  No Python and no pipeline code is run to write it.
- **It is kept separate from the pipeline logs** (`0raw/<ds>.0raw.pipeline_log.txt` and
  `annot/<ds>.annot.pipeline_log.txt`). Those record what the scripts did, each line tied to a
  `cellPipe` commit; mixing Claude's edits into them would blur what actually ran. `summary` reads
  both kinds and says which is which.
- **What a line records**: the skill, the setting or file changed with its old and new value, and the
  reason when the user gave one. The same information the skill reports on screen, so the log is the
  record of that report rather than a second account of it.

`shared/logging.md` holds the path, the format and the line shapes; every `SKILL.md` links it and
carries the rule that it appends.

### 12.6 `.X` is raw counts, from `0raw.h5ad` to the final `annot.h5ad`

The invariant the user requires. What I verified in the code:

- `0raw.py` ends with `cp.check_raw_output(adata)` (`templates/0raw.template.py:76`), which fails
  unless `.X` holds raw counts.
- `annot.py` RUN 1 calls it again after cell QC (`templates/annot.template.py:108`).
- `cp.umapHarmony` does **not** touch `.X`: it builds a separate normalised AnnData for HVG selection,
  scaling and PCA (`cellPipe.py:384-393`). So the invariant survives integration by construction.
- **RUN 2 writes the final object with no such check** (`templates/annot.template.py`, after
  `cp.removeLowQual`). This is the gap.

Two measures, because they cover different cases:

1. **In the template**: assert raw counts immediately before the final `adata.write_h5ad(ANNOT_H5AD)`
   in RUN 2, and log the result. This is the one change to `templates/annot.template.py`, and it
   amends the non-goal in section 3. The lighter `cp._is_raw_counts(adata.X)` is enough here;
   `check_raw_output` additionally re-checks metadata columns that RUN 2 does not alter.
2. **In the skill**: `run2_annot_UMAP` checks the saved object read-only after the run and reports
   the result. This covers the dataset scripts that already exist, because changing the template does
   not change a script already generated.

The standing rule, carried in all nine `SKILL.md` files: **no skill writes, suggests or accepts
normalised values in `.X`**, at any stage, in any script it edits. Normalised data belongs in a layer
or a temporary object, never in `.X`.

### 12.7 `datasets_processed/` is gone and stays gone

Confirmed by the user. No file in the repository mentions it; nothing to do.

### 12.8 Integration key: patient by default

Recorded in 12.3. `INTEGRATE_BY = "patient"` is the default and is not re-asked per dataset; the skill
names `"batch"` as the alternative in one line and switches on request.

### 12.9 Seeds: already set everywhere, but not recorded

The user asked to make sure all the seeds are set. I audited every random step in `cellPipe.py`
rather than assume. **They are all seeded**, and no step uses an unseeded generator:

| Step | Call | Seed |
|---|---|---|
| PCA | `sc.pp.pca(..., random_state=seed)` (`cellPipe.py:393`) | `umapHarmony(seed=0)` |
| Harmony | `hm.run_harmony(..., random_state=seed)` (`:356`) | `run_harmony(seed=0)` |
| Neighbours | `sc.pp.neighbors(..., random_state=seed)` (`:329, :556, :600, :753`) | 42 |
| UMAP | `sc.tl.umap(..., random_state=seed)` (`:331`) | `run_umap(seed=42)` |
| Leiden | `sc.tl.leiden(..., random_state=seed)` (`:557, :601, :758`) | 42 |
| Subsampling for the marker tables | `np.random.default_rng(seed)` (`:560, :589, :689`) | 42 |
| Point shuffling in the UMAP figures | `np.random.default_rng(SHUFFLE_SEED)` (`:1059`) | constant |
| Subcluster stability check | `stability_seeds=(0, 1, 2)` (`:662`) | fixed triple |

One assumption of mine was wrong and is corrected here: Harmony in this environment is **not** seeded
through PyTorch. `harmonypy` 2.1.0 passes `random_state` straight into its C++ implementation
(`harmony.py:378`), so no `torch.manual_seed` is needed and adding one would do nothing.

**So the gap is not missing seeds. It is that the seeds are invisible.** They live as function
defaults, they are not in the USER INPUT block of either template, and no log line records them. A run
is reproducible, but you cannot prove it from the log, and if a default ever changed, nothing would
show it.

Two measures, both logging only, no behaviour change:

1. **The template logs the seeds at the start of every run**, beside the `cellPipe` commit it already
   records. This is the second change to `templates/annot.template.py`, and the non-goal in section 3
   is amended for it.
2. **`summary` reports the seeds and `N_THREADS` of each run** from those log lines, and says "not
   recorded" for runs made before this change.

**A seed is not added to the USER INPUT block.** The functions use two different values by design
(0 for PCA and Harmony, 42 for neighbours, UMAP, Leiden and subsampling). Collapsing them into one
`SEED` would change the results of every existing dataset on the next run, for no gain. Skills carry
the rule in 7.2 instead: never change a seed unless the user asks.

**One honest caveat, which no seed can fix.** `N_THREADS` sets the thread count for the numerical
libraries and is passed to Harmony. Parallel reductions can sum in a different order at a different
thread count, so two runs with identical seeds but different `N_THREADS` may differ in the last
digits, and a clustering boundary can land differently in rare cases. Runs are reproducible at a
fixed `N_THREADS`, which is why `summary` reports it next to the seeds.
