# Setting up the pipeline (new teammate, or a first dataset)

Use when someone says "set up this pipeline", "install taxon", "install cellPipe" or "set up a new
dataset" on an account that has no pipeline yet.

The pipeline is distributed as the **`taxon`** Claude Code plugin, from a private git repository. Your clone
supplies `cellPipe.py`, the markers and the templates directly, so those are whatever commit you last
pulled. The skill documents are **not** read from the clone: the install copies them, so updating takes
two actions, not one (see Staying current).

**Prerequisites** (both already true for this lab): your own Claude Code installation and login on this
machine, and a GitHub account that can read the repository.

## 1. Install

```bash
# The folders must exist before the install: the config options are typed as directories.
mkdir -p $HOME/datasets

git clone git@github.com:yangroroe/taxon.git ~/taxon
claude plugin marketplace add ~/taxon
claude plugin install taxon@oylab \
  --config pipeline_dir=$HOME/taxon \
  --config datasets_root=$HOME/datasets \
  --config python=/home/ouyangjfc/home/yylim/miniconda3/envs/gongbaiwan/bin/python
```

The clone is added as a **local-path** marketplace, but installing still **copies** the `plugins/taxon`
subtree into `~/.claude/plugins/cache/yylim/taxon/<version>/`, and the session reads the skill from that
copy. The copy is keyed by the `version` in `plugin.json`, so a `git pull` alone never changes the skill
you are running. There is no `claude plugin configure` subcommand; to change a value later, use
`/plugin` inside a session.

You type these three values **once**, in that install command. They are stored in your own
`~/.claude/settings.json` and Claude reads them in every session afterwards - nobody has to state a path
again. To change one later, use `/plugin` inside a session.

In this file and the other reference documents, `<pipeline_dir>`, `<datasets_root>` and `<PY>` stand for
those configured values. SKILL.md carries the real paths, so Claude substitutes them
when it gives you a command; the brackets are only how these documents write them.

The three values:

| Option | What it is |
|---|---|
| `pipeline_dir` | absolute path of your clone. `cellPipe.py`, `markers/` and `templates/` are read from here, and generated scripts put it on `sys.path`. |
| `datasets_root` | holds your dataset collections, as `<datasets_root>/<collection>/<ds>/`. |
| `python` | the interpreter. The default is the shared `gongbaiwan` environment, which works today; `env/PROVENANCE.md` is what you need to rebuild it. |

Then verify:

```bash
bash ~/taxon/scripts/check_install.sh $HOME/taxon
```

`check_install.sh` must print `OK`. It fails if `pipeline_dir` is wrong or the clone is incomplete -
in particular if `markers/umap-reference/layout/` does not hold all 12 CSVs, which would quietly weaken
the annotation position check rather than raise an error.

## 2. Staying current

```bash
git -C <pipeline_dir> pull                 # code, markers, templates: live immediately
claude plugin marketplace update oylab     # re-read the marketplace
claude plugin update taxon@oylab           # re-copy the skill, then restart Claude Code
```

The pull alone updates `cellPipe.py`, `markers/` and `templates/`, because your scripts read those from
the clone. It does **not** update this skill. `plugin update` compares versions, so it re-copies only
when the maintainer bumped `version` in `plugins/taxon/.claude-plugin/plugin.json`; if the version is
unchanged it reports "already at the latest version" and leaves your old copy in place. To check what
you are actually running:

```bash
grep -m1 '"version"' ~/.claude/plugins/cache/yylim/taxon/*/.claude-plugin/plugin.json
```

One dataset should be produced by one `cellPipe` commit, so finish the dataset you are on and pull
between datasets. If you have already pulled mid-dataset, either re-run from RUN 1 or accept that the
logs name two commits - say which, do not leave it implicit.

## 3. Repository layout

```
<pipeline_dir>/                        your clone; marketplace root
├── .claude-plugin/marketplace.json    marketplace `yylim`
├── plugins/taxon/                     the plugin
│   ├── .claude-plugin/plugin.json     the four userConfig options
│   ├── skills/                        the nine stage skills
│   └── shared/                        pages they share
├── cellPipe.py                        shared functions, serves every dataset
├── markers/                           pbmcMarkers.csv, umap-reference/ (incl. layout/)
├── templates/                         0raw.template.py, annot.template.py
├── env/                               requirements.lock.txt, environment*.yml, PROVENANCE.md
├── CLAUDE.md                          generic pipeline rules
├── CHANGELOG.md                       one dated line per change, newest first
└── scripts/                           maintenance checks (not for day-to-day use)

<datasets_root>/<collection>/<ds>/     one folder per dataset
├── rawData/                           inputs, never modified
├── 0raw/                              <ds>.0raw.py and its outputs
└── annot/                             <ds>.annot.py, its outputs, figures/

```

`pbmcMarkers.csv` is the only source of cell-type genes and labels (columns `Celltype, L1, L2, Type,
Dir, Gene`; see annotation.md). A dataset uses it through `MARKERS = "pbmcMarkers.csv"` in its annot.py,
which `cellPipe.py` resolves to `<pipeline_dir>/markers/`. Do **not** copy marker files into dataset
folders; a tissue other than PBMC gets its own file in `<pipeline_dir>/markers/` with the same columns
(`Dir = neg` rows included).

## 4. How generated scripts are written

Dataset scripts are **written with their values filled in**: the dataset name and the absolute paths
appear as plain strings near the top of the script, as in any hand-made script, so it runs the same from
a terminal, `nohup`, VS Code or a REPL. The user states the values once; Claude writes them in.

- The templates in `templates/` carry four placeholders: `<ds>` (dataset name, also the file stem),
  `<dataset_dir>` (absolute path of `<collection>/<ds>/`, trailing `/`), `<pipeline_dir>` (absolute path
  of the clone, trailing `/`).
- Generate a script by copying the template and replacing the placeholders everywhere (docstring,
  comments, code) with the user's values. Then check: no `<` placeholder is left
  (`grep -n "<ds>\|<dataset_dir>\|<pipeline_dir>"`), `<PY> -I -m py_compile` passes, and
  show the user the filled-in lines (`datasetName`, `dataset_dir`, `sys.path.insert`)
  before anything runs.
- Never derive names or paths from `__file__` or the working directory. Never leave a path from another
  person or machine in a script: use the values given for this setup.
- Every tunable setting (cutoffs, resolutions, samples to drop, raw file name, thread count) lives in the
  boxed USER INPUT block, never inside the code below it.
- Scripts run as files (`<PY> <script>`), in the background with `nohup` for long jobs. Pasting a whole
  script into a Python REPL does not work (auto-indent or "multiple statements" errors, depending on the
  REPL); to step through one, use `exec(open(path).read())` or an interactive window with `# %%` cells.
- Scripts put the pipeline folder first on the path (`sys.path.insert(0, ...)`, never `append`), so a
  script uses the `cellPipe.py` of its own clone even when another copy is importable.

## 5. Python environment

Needs: `scanpy`, `anndata` (>= 0.10: `anndata.io.read_elem` is used), `harmonypy`, `igraph`, `leidenalg`,
`torch` (CPU is enough), `umap-learn`, `pynndescent`, `numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`,
`h5py`, `openpyxl`.

**Exact versions, the platform and the packager versions are in `<pipeline_dir>/env/PROVENANCE.md`**; do
not keep a second version list here. To rebuild the environment, read that file first - note in
particular that `environment.min.yml` omits the pip-only `harmonypy` and `torch`.

Check with one `import` line; install only after the user agrees, never into an environment they did not
choose. In VS Code, the interpreter must be the configured one (Python: Select Interpreter), or scripts
run from the editor use another Python.

### 5b. Optional: `import cellPipe` in interactive sessions

Scripts need nothing (they add the pipeline folder themselves). For a bare Python prompt, VS Code or
`screen`, offer a one-line path file in the environment: `<PY> -c "import site; print(site.getsitepackages()[0])"`
gives the folder; write `<pipeline_dir>` as the only line of `cellpipe.pth` there. Ask first (the
environment may be shared); never use `PYTHONPATH` or copy / symlink `cellPipe.py` (it breaks `markers/`
and the logged commit). New datasets need no change; it only breaks if the clone moves (edit the line).

## 6. Verify (read-only, no real data)

- `bash <pipeline_dir>/scripts/check_install.sh <pipeline_dir>` prints `OK`.
- `<PY> -I -m py_compile <pipeline_dir>/cellPipe.py <pipeline_dir>/templates/*.py`
- `<PY> -I -c "import sys; sys.path.insert(0, '<pipeline_dir>'); import cellPipe as cp; print(len(cp.load_markers('pbmcMarkers.csv')))"`
  prints the number of L1 groups.
- `claude plugin list` shows `taxon@oylab`.
- In a session, ask Claude to state the three configured paths. Each must be a real absolute path; a
  literal `user_config` placeholder left unsubstituted means a key is misspelled in the skill text - report it, do not work
  around it.
- If 5b was done: the same import from a different working directory prints a path under `<pipeline_dir>`.

## 7. Add a dataset (first or later)

1. `mkdir -p <datasets_root>/<collection>/<ds>/{rawData,0raw,annot/figures}`; the user puts the inputs in
   `rawData/`.
2. Generate `0raw/<ds>.0raw.py` and `annot/<ds>.annot.py` from `templates/`, filling the four
   placeholders with this dataset's values (section 4), then run the checks listed there and show the
   filled lines to the user.
3. Look at the inputs (read-only, backed mode for big files) and write only sections 1-3 of the 0raw
   script (author PCA / UMAP kept in `obsm` if the file has them: new-dataset.md); set `RAW_FILE` and
   `DROP_SAMPLES` in its USER INPUT. Follow new-dataset.md for the contract and the annot settings.
4. Do not run anything on real data: give the user the commands. Running and annotating follow SKILL.md.

## Never

Run any part of the pipeline (the user runs it manually: give the command, run it only if they then say
yes); modify files in `rawData/`; kill processes you did not start; write outside `<datasets_root>`
and the clone; read another person's home directory even though it is group-readable;
leave a placeholder or another person's path in a script.

