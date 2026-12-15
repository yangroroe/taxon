# Environment provenance

The pipeline's Python environment as it stood when this record was made. Regenerate all four files in
`env/` whenever the environment changes, and add a dated line to `CHANGELOG.md`.

Recorded: 2026-12-15, on monster2.

| Item | Value |
|---|---|
| OS | AlmaLinux 8.10 (Cerulean Leopard) |
| Kernel | 4.18.0-553.148.1.el8_10.x86_64 |
| Hardware | 192 cores, ~2 TB RAM |
| Packager | conda 26.1.1 (no mamba installed) |
| Packager | pip 26.2.2 |
| Python | 3.13.16 |
| Container runtime | apptainer 1.5.2-1.el8 — available on monster2, **not used by this pipeline** |
| Environment | `gongbaiwan`, 179 packages |

The container runtime is recorded because the lab uses Apptainer for other work (`bulkRNA`, `comet`,
`cutntag` definitions and images). This pipeline runs outside any container, directly against the conda
environment. Building an image is a possible later step, not something any current result depended on.

## Key packages

| Package | Version | Package | Version |
|---|---|---|---|
| scanpy | 1.12.4 | numpy | 2.5.2 |
| anndata | 0.13.4 | scipy | 1.18.1 |
| harmonypy | 2.1.0 | pandas | 3.0.6 |
| igraph | 1.0.0 | matplotlib | 3.11.2 |
| leidenalg | 0.12.0 | seaborn | 0.13.2 |
| torch | 2.14.1+cpu | h5py | 3.16.0 |
| umap-learn | 0.5.12 | openpyxl | 3.1.5 |
| pynndescent | 0.6.0 | | |

`anndata` must stay at 0.10 or above: the pipeline uses `anndata.io.read_elem`.

## Which file to use

| File | Use it for |
|---|---|
| `requirements.lock.txt` | the exact pip state — 179 packages, pinned, as `pip freeze` reported them |
| `environment.yml` | reproducing on AlmaLinux 8.10: a full `conda env export`, build strings pinned, including its own `pip:` section |
| `environment.min.yml` | reproducing on any other OS: `conda env export --from-history`, so only what was explicitly asked for, unpinned apart from `python=3.13` |

**`environment.min.yml` alone does not produce a working environment.** It lists only the
conda-declared packages, and the pipeline's `harmonypy` and `torch` were installed with pip, so they do
not appear in it. Rebuild from it and then install the pip-only packages from `requirements.lock.txt`.

Verify any rebuild with `bash env/check_provenance.sh`, which fails if the lock file and the live
environment have drifted apart.
