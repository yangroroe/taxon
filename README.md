# taxon

A Claude Code plugin for the lab's PBMC single-cell pipeline. It carries nine skills, one per stage of
the workflow, the shared `cellPipe.py`, the marker vocabulary and the dataset script templates, so
everyone runs the same pipeline from the same commit.

The workflow it drives, per dataset:

```
<ds>.0raw.py  ->  <ds>.annot.py RUN 1  ->  fill <ds>.claude.output.csv  ->  RUN 2
```

**Claude never runs the pipeline.** It edits scripts and settings, reads logs and tables, and gives you
the command. You run it. Claude may start a run only if it suggested the command and you then say yes.

## Prerequisites

- Your own Claude Code installation and login on monster2.
- A GitHub account with read access to this repository. Ask the maintainer (`yangroroe`) to add you.
- An SSH key on this machine registered with that GitHub account. If `ssh -T git@github.com` does not
  greet you by name:

  ```bash
  ls ~/.ssh/id_ed25519.pub || ssh-keygen -t ed25519 -C "$(whoami)@monster2"
  cat ~/.ssh/id_ed25519.pub
  ```

  Paste that public key at <https://github.com/settings/ssh/new>, then re-run `ssh -T git@github.com`.
  GitHub has not accepted account passwords for git over HTTPS for years, so without a key you would
  need a personal access token instead; on a shared machine prefer the key. If you do use a token, clone
  `https://github.com/yangroroe/taxon.git` and use `credential.helper 'cache --timeout=3600'` rather
  than `store`, which writes the token to disk in plaintext.

## Install

```bash
# The folders must exist before the install: the config options are typed as directories.
mkdir -p $HOME/datasets

git clone git@github.com:yangroroe/taxon.git ~/taxon
claude plugin marketplace add ~/taxon
claude plugin install taxon@oylab \
  --config pipeline_dir=$HOME/taxon \
  --config datasets_root=$HOME/datasets \
  --config python=/home/ouyangjfc/home/yylim/miniconda3/envs/gongbaiwan/bin/python

bash ~/taxon/scripts/check_install.sh $HOME/taxon
```

The last command must print `OK`. Then start a Claude Code session. The nine skills load as:

| Skill | Stage |
|---|---|
| `/taxon:run0_setup` | dataset folders, raw files into one h5ad |
| `/taxon:run0_cleanH5ad` | write and settle `0raw.py` |
| `/taxon:run1_QC` | QC histograms, choose the cutoffs |
| `/taxon:run1_annot_harmony` | cell QC, Harmony, clustering |
| `/taxon:run1_annot_subcluster` | split mixed clusters (optional) |
| `/taxon:run1_annot_claudeLabel` | fill `claude.output.csv` |
| `/taxon:run2_annot_UMAP` | final object and figures |
| `/taxon:query` | explain the workflow, judge whether a request is possible |
| `/taxon:summary` | what was done to this dataset |

You do not have to name a skill: describing the task loads the right one.

**Updating takes two actions, not one.** Your clone supplies `cellPipe.py`, the markers and the
templates directly, so a pull updates those at once. The skills are **copied** at install time into
`~/.claude/plugins/cache/oylab/taxon/<version>/`, and your session reads them from that copy:

```bash
git -C ~/taxon pull                        # code, markers, templates: live immediately
claude plugin marketplace update oylab     # re-read the marketplace
claude plugin update taxon@oylab           # re-copy the skills, then restart Claude Code
```

`claude plugin update` compares version strings, so it re-copies only when the maintainer bumped
`version` in `plugins/taxon/.claude-plugin/plugin.json`. There is no `claude plugin configure`
subcommand; to change a config value later, use `/plugin` inside a session.

You give these three values **once**, in the install command above. Claude reads them from your own
`~/.claude/settings.json` in every session afterwards, so you never state a path again. Use `/plugin`
inside a session to change one.

### The three settings

| Setting | What it is |
|---|---|
| `pipeline_dir` | absolute path of your clone. `cellPipe.py`, `markers/` and `templates/` are read from here, and generated dataset scripts put it on `sys.path`. |
| `datasets_root` | holds your dataset collections, as `<datasets_root>/<collection>/<ds>/`. |
| `python` | the interpreter. The default is the shared `gongbaiwan` environment. |

The default interpreter is a shared environment on monster2 and works today. `env/PROVENANCE.md` records
the exact versions, the platform and the packager versions needed to rebuild it elsewhere.

## Updating

```bash
git -C ~/taxon pull                        # code, markers, templates: live immediately
claude plugin marketplace update oylab     # re-read the marketplace
claude plugin update taxon@oylab           # re-copy the skills, then restart Claude Code
```

**The pull alone does not update the skills.** Your scripts read `cellPipe.py`, `markers/` and
`templates/` from the clone, so those are current the moment you pull. The skills are a *copy*, made
at install time under `~/.claude/plugins/cache/oylab/taxon/<version>/`, and your session reads them
from there.

`claude plugin update` compares version strings. If the maintainer did not bump `version` in
`plugins/taxon/.claude-plugin/plugin.json`, it reports "already at the latest version" and leaves
your old copy in place — the same message you get when you really are current. To see what you are
actually running:

```bash
grep -m1 '"version"' ~/.claude/plugins/cache/oylab/taxon/*/.claude-plugin/plugin.json
```

Claude reports when your clone is behind `origin`, but never pulls for you. **One dataset should be
produced by one `cellPipe` commit**, so finish the dataset you are on and pull between datasets. Every
pipeline log records the commit it ran, which is how a result stays traceable.

## Where results go

Each dataset's outputs stay in its own `annot/` folder under your `datasets_root`. Nothing in the plugin
reads or writes another person's files, and results are not pooled anywhere.

## Contributing

Changes go through pull requests. Any collaborator may review; there is no single required reviewer.

You may commit to `markers/pbmcMarkers.csv` and add files to `markers/umap-reference/layout/`, provided
you keep the existing `Celltype, L1, L2, Type, Dir, Gene` columns and the existing collection and dataset
naming. The reference machinery depends on both.

Every change to `cellPipe.py`, `markers/`, the skill or `env/` gets one dated line in `CHANGELOG.md`,
newest first, saying what changed and any edit that dataset scripts need. `cellPipe.py` serves every
dataset: keep existing defaults and signatures and add options instead, test on small synthetic AnnData,
never on real data.

Before opening a pull request:

```bash
bash scripts/check_docs.sh                      # no foreign paths, no unknown config keys
bash env/check_provenance.sh                    # the pip lock still matches the live environment
claude plugin validate .claude-plugin/marketplace.json
claude plugin validate plugins/taxon
```

## Layout

```
.claude-plugin/marketplace.json    marketplace `oylab`
plugins/taxon/                     the plugin: manifest + skills/ (nine) + shared/ (common pages)
cellPipe.py                        shared pipeline functions
markers/                           pbmcMarkers.csv, umap-reference/ (incl. 12 layout CSVs)
templates/                         0raw.template.py, annot.template.py
env/                               requirements.lock.txt, environment*.yml, PROVENANCE.md
scripts/                           maintenance checks
CLAUDE.md, CHANGELOG.md, docs/     rules, history, design and plan
```

Server etiquette for this shared machine is in
`plugins/taxon/shared/server-rules.md`. Read it before starting, watching or stopping any
job.
