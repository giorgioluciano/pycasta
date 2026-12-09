# pycasta2

Local pocket analysis of protein structures: an alternative to CASTp that runs on
your machine. `pycasta2` computes the exact weighted alpha complex of a PDB file,
extracts the pockets and cavities, and reports their measures. It can analyze a
single PDB file or a whole directory.

License: GPL-3.0-or-later.

> The legacy `pycasta` 1.0.x package on PyPI is a different, MIT-licensed code base
> and is not modified by this project.

## Requirements

- Python 3.10 or newer for `pycasta2` itself; the geometric backend needs 3.11 or
  newer (3.12 is the reference environment).
- `pocketlab`, the C++ backend (CGAL). It is installed separately: see
  [docs/install_cgal.md](docs/install_cgal.md).

## Install

    pip install -e .

`pycasta2 run` and `pycasta2 batch` stop with an error message and exit code 2 if
`pocketlab` is not installed.

## Usage

Analyze one PDB file:

    pycasta2 run examples/1fkf.pdb --out out_1fkf

Analyze a directory of PDB files:

    pycasta2 batch --pdb-dir pdbs --out out_batch

Compute the exact analytic measures of a finished run (slow, optional):

    pycasta2 measures COMPLEX MANIFEST RESULTS --workers 4

Each run writes a complex file, `manifest.json` and a results file to `--out`.

### Main options

| Command | Option | Meaning |
| --- | --- | --- |
| `run` | `--radius-model` | `pycasta_universal`, `alpha41_opls`, `vadar15_richards`, `explicit`, `castp_protor`, `castp_protor_se`, `castp_protor_se_p`, `legacy_element` |
| `run` | `--probe-radius` | probe radius added to the atomic radii |
| `run` | `--radii-file`, `--param-file` | explicit radii (with `explicit`) or a parameter table |
| `batch` | `--pdb-dir`, `--list` | directory of PDB files; optional list of codes or paths, one per line |
| `batch` | `--radius-model`, `--probe` | same as for `run` |
| `batch` | `--clean` | analyze a cleaned copy: first model, one conformation, no hydrogens |
| `batch` | `--measures {none,all}` | `all` also runs the analytic measures (slow) |
| `batch` | `--jobs`, `--workers`, `--timeout`, `--force`, `--limit` | parallelism, per-structure timeout, re-run finished entries, cap the number of structures |
| `batch` | `--threshold`, `--min-ligand-atoms`, `--classes` | ligand-based evaluation settings |

Run `pycasta2 COMMAND --help` for the full list. The radius models are described in
[docs/radius_models.md](docs/radius_models.md).

## Benchmark: COACH420

420 structures, 653 ligands. A ligand is counted as located when the centroid of a
pocket lies within 4 A of one of its atoms (ligands with at least 6 atoms).
Counts are Top-1 / Top-3 / Top-5 out of 653 ligands.

| Method | Top-1 | Top-3 | Top-5 |
| --- | --- | --- | --- |
| pycasta2 `tetvol` | 300 | 370 | 389 |
| pycasta2 `support` | 298 | 366 | 389 |
| CASTp `vol_ms` | 289 | 366 | 383 |
| CASTp `area_ms` | 288 | 357 | 378 |
| CASTp `area_sa` | 287 | 369 | 385 |
| CASTp `id` (= `vol_sa`) | 283 | 368 | 388 |

Radii fell back to the default for 211 of 932,967 atoms (0.023%) on the original
PDB files. Four structures (`1h1pa`, `1h1sa`, `1ydse`, `1ydte`; phosphorylated residues) were re-run with `castp_protor_se_p` (P radius 1.82 A, NucProt P4H0u) and merged; the merged result covers all 420 structures and 653 ligands.

The benchmark datasets are not part of this repository. The evaluation scripts are
in [benchmarks/](benchmarks/); data download instructions will be published together
with the article. The summary tables are in [notes/](notes/).

## Repository layout

- `src/pycasta2/`: the package
- `tests/`: unit and regression tests (`python -m pytest tests`)
- `benchmarks/`: benchmark and evaluation scripts
- `tools/`: maintenance and validation scripts
- `docs/`: build guide, radius models, [methods, validation and limits](docs/CASTP_CLONE_METHODS.md), CASTp comparison tables, provenance of reference data and of the build environment
- `examples/`: a small example structure