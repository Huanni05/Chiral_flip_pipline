# one_chiral_flip_pipeline

A computational pipeline for categorizing binding conformations of one-chiral-flip pairs: one-center enantiomers and epimers.

## Data

To test or reproduce the pipeline, download the "test" and "Notebook_reproduce_data" folders from [Zenodo](https://doi.org/<replace-with-created-DOI>) and place them under `Data/`. 
To run the pipeline on your own CIF files, place your mmCIF files (`*.cif.gz`) in `Data/mmCIF/`.

## Prerequisites

You need all of the following before running the pipeline. Creating the conda env is in [Installation](#installation).

| What | Detail |
| ---- | ------ |
| Python 3.13 conda env `categorize_pipeline` | From `environment.yml`. Provides RDKit, BioPython, pandas, gemmi, CDPKit (CDPL), and the other Python packages. |
| [Schrödinger](https://www.schrodinger.com/) | Commercial license. PrepWizard, `structconvert`, `structalign`. Set `SCHRODINGER` to your install root. |
| [UniCON](https://www.zbh.uni-hamburg.de/forschung/amd/software/unicon.html) | Academic / non-commercial via the [NAOMI ChemBio Suite](https://software.zbh.uni-hamburg.de). Not shipped here. Place the unpacked tree at `Data_preprocess/unicon_1.5.0/` (`…/unicon` binary). Activate with `./unicon --license …`. |
| [LigandExtractor](https://www.zbh.uni-hamburg.de/forschung/amd/software/ligandextractor.html) | Same NAOMI terms as UniCON. Not shipped here. Place the unpacked tree at `Alignment/LigandExtractor_1.0.1/` (`…/LigandExtractor` binary). Activate with `./LigandExtractor --license …`. |
| [EDIAscorer](https://www.zbh.uni-hamburg.de/forschung/amd/software/ediascorer.html) | Same NAOMI terms as UniCON. Not shipped here. Place the unpacked tree at `EDIA_analysis/EDIAscorer_1.4.0/` (`…/EDIAscorer` binary). Activate with `./EDIAscorer --license …`. |
| PDB mmCIF input | Gzipped `*.cif.gz` in **`Data/mmCIF/`**. |
| Network | RCSB / UniProt APIs during Data Preprocess (unless you skip those steps). |

Test data is under `Data/test/mmCIF/`. Run it with:

```bash
one-chiral-flip-pipeline --mmcif-source Data/test/mmCIF all
```

Outputs are written under `Data/test/`.

## Overview

This project develops a computational pipeline to:

1. Retrieve protein structures from the PDB that contain one-chiral-flip pairs.
2. Filter and annotate those structures with ligand and target information.
3. Align paired complexes on the same protein (UniProt ID).
4. Exploration of interpretable features to characterize one-chiral-flip binding modes.

## Pipeline stages

| Stage | Directory | Documentation |
| ----- | --------- | ------------- |
| 1. Data Preprocess | [Data_preprocess/](Data_preprocess/) | [README.md](Data_preprocess/README.md) |
| 2. Alignment | [Alignment/](Alignment/) | [README.md](Alignment/README.md) |
| 3. Pharmacophore generation | [Pharmacophore_generation_after_alignment/](Pharmacophore_generation_after_alignment/) | [README.md](Pharmacophore_generation_after_alignment/README.md) |
| 4. Categorization | [Categorization/](Categorization/) | [README.md](Categorization/README.md) |

**Convention:** scripts live in stage directories; pipeline outputs live under [Data/](Data/).

The [one_chiral_flip_pipeline](one_chiral_flip_pipeline/) package provides a unified CLI and Python API that wraps the same `run_*.sh` drivers documented below.

---

## Directory layout

```
one_chiral_flip_pipeline/
├── README.md
├── LICENSE                       # MIT
├── pyproject.toml
├── environment.yml               # Python 3.13 conda env
├── requirements.txt
├── one_chiral_flip_pipeline/     # Unified Python package (CLI + API)
├── src/enantiomer_binding_conformation/
├── Data/                         # Pipeline inputs and outputs
├── Data_preprocess/              # Stage 1 scripts
├── Alignment/                    # Stage 2 scripts
├── Pharmacophore_generation_after_alignment/   # Stage 3 scripts
└── Categorization/               # Stage 4 scripts
```

---

## Installation

```bash
git clone git@github.com:Huanni05/one_chiral_flip_pipeline.git
cd one_chiral_flip_pipeline

conda env create -f environment.yml
conda activate categorize_pipeline
python -m pip install -e .
```

---

## Package usage

### Command-line interface

Run one stage or the full workflow:

```bash
# Single stage
one-chiral-flip-pipeline preprocess
one-chiral-flip-pipeline alignment
one-chiral-flip-pipeline pharmacophore
one-chiral-flip-pipeline categorization

# Full pipeline (stops on first failure)
one-chiral-flip-pipeline all

# Pass flags through to the underlying bash driver (note the -- separator)
one-chiral-flip-pipeline preprocess -- --skip-uniprot --skip-prepwizard
one-chiral-flip-pipeline alignment -- --skip-structalign
one-chiral-flip-pipeline pharmacophore -- --skip-generation
```

Common options:

| Flag                  | Purpose                                                      |
| --------------------- | ------------------------------------------------------------ |
| `--project-root PATH` | Repository root (default: auto-detect from install location) |
| `--schrodinger PATH`  | Set `SCHRODINGER` for stages that need Schrödinger           |
| `--mmcif-source PATH` | Set `MMCIF_SOURCE` for preprocess (default: `Data/mmCIF`) |
| `--python-cmd PATH`   | Set `PYTHON_CMD` for subprocess Python scripts               |
| `--json`              | Print structured result summary (metrics + output paths)     |
| `--continue-on-error` | With `all`, keep running after a failed stage                |

Each stage prints a result summary when it finishes (file counts, category breakdowns, etc.). Use `--json` for machine-readable output.

### Python API

Run from the repository root after `pip install -e .`. Set `SCHRODINGER` in the environment, or pass `schrodinger="..."` to `PipelineConfig`. Stages run in order: `preprocess`, `alignment`, `pharmacophore`, `categorization`. Outputs are written under `Data/` (or `Data/test/` for the test mmCIF).

```python
from one_chiral_flip_pipeline import PipelineConfig, run_stage, run_all

# Test mmCIF (outputs under Data/test/). For Data/mmCIF omit mmcif_source.
config = PipelineConfig(mmcif_source="Data/test/mmCIF")

run_all(config, stop_on_error=True)

# One stage (previous stages must already have finished)
run_stage(config, "preprocess")

# Same skip flags as the bash drivers
run_stage(config, "preprocess", extra_args=["--skip-uniprot", "--skip-prepwizard"])
```

`PipelineConfig` options match the CLI: `mmcif_source`, `schrodinger`, `python_cmd`, `project_root`. The API calls the same `run_*.sh` drivers.

## License

This project is licensed under the [MIT License](LICENSE). Copyright (c) 2026 Huanni Zhang.

## Citation



## Credits

This package was created with [Copier](https://github.com/copier-org/copier) and the [NLeSC/python-template](https://github.com/NLeSC/python-template).
