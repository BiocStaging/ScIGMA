# Validation of ScIGMA

Analysis mode: **exploratory**. Every number is descriptive; the comparisons made are listed in
the outputs (`comparisons_log.csv`, `cnv_comparisons_log.csv`) and in `docs/decision_log.md`.

One folder per validation, each with its scripts (`R/`), its README and, where it applies, its
Slurm script:

| Folder | What is validated | Datasets |
|---|---|---|
| `genotypes/` | Genotypes imputed by COMPASS: the masking experiment (hidden genotypes, 5 to 90 %, against simple baselines) and the tuning of the chains of COMPASS (chains x chain length x seeds, with the CPU time and the peak memory of each run) | 4 cell lines (`validation.yml`); patient (`--config=`) |
| `cnv/` | Copy number of the clones (CNV tab): robustness to hidden counts and agreement with published copy ratios (DepMap) | 4 cell lines; patient (robustness only) |
| `patient/` | A patient file against its bulk results: sex, pseudobulk allele frequencies and copy number, single-cell analysis with the steps of the application; then the genotype and copy-number validations on the patient | patient (`patient.example.yml`) |
| `common/` | `00_common.R`: the package, the configuration, the output folders, the grids of the tasks, COMPASS in a measured process | |

## Installation

The scripts need a ScIGMA that has the validation functions (`R/fct_validation.R` of this
repository). Install it once; COMPASS loaded with `pkgload::load_all()` is compiled without
optimisation and runs about 20 times slower (`SCIGMA_SOURCE=<repository>` does that, for
development only). From `reproducibility/`:

```sh
Rscript -e 'install.packages("..", repos = NULL, type = "source")'   # into the renv library
```

Every script is run from `reproducibility/`, e.g. `Rscript validation/genotypes/R/run_local.R`.

## Configuration

`validation.yml` holds the parameters and seeds of the 4-cell-lines dataset for the three
validations (filters, variants, masking, COMPASS, labels of the cells, copy number, tuning). A
patient has its own copy of `patient/patient.example.yml` in the git-ignored `reproducibility/data/`
folder, given to every script with `--config=<file>` (a runner passes it on to the scripts it
starts). Paths in a configuration are relative to the folder of that file.

## Data and results

Raw data stay where they are, read-only: `reproducibility/data/` (4-cell-lines file, labels of the
cells, patient configuration; git-ignored) and the patient file outside the repository. Each run
writes to a new dated folder (never overwritten, git-ignored) under `results/validation/`:

| Validation | 4 cell lines | Patient |
|---|---|---|
| Genotypes | `genotypes/masking/`, `genotypes/tuning/`, `genotypes/tuning_merged/` | `patient/<id>/genotypes/masking/`, `.../genotypes/tuning/`, `.../genotypes/tuning_merged/` |
| Copy number | `cnv/` | `patient/<id>/cnv/` |
| Patient | | `patient/<id>/pseudobulk/`, `patient/<id>/singlecell/` |

The prepared data of a run (`inputs.rds`, counts) are in its folder, with a copy of the
configuration and `session_info.txt` (versions, commit).

Two scripts that open the same HDF5 file at the same time can fail with "Unable to open file"
(HDF5 file locking); the runners start them one after another. To run several at once, set
`HDF5_USE_FILE_LOCKING=FALSE` (the file is only read).

## Files

- `common/00_common.R`
- `genotypes/`: `R/10_prepare.R`, `R/20_task.R`, `R/30_collect.R`, `R/run_local.R`, `sbatch_masking.sh` (masking);
  `R/60_tuning_task.R`, `R/compass_process.R`, `R/61_tuning_collect.R`, `R/62_tuning_merge.R`, `R/63_tuning_rescore.R`,
  `R/run_tuning_local.R`, `sbatch_tuning.sh` (tuning)
- `cnv/`: `R/40_cnv_prepare.R`, `R/41_cnv_masking.R`, `R/42_cnv_reference.R`, `R/43_cnv_collect.R`, `R/run_cnv_local.R`
- `patient/`: `patient.example.yml`, `R/50_patient_prepare.R`, `R/51_patient_singlecell.R`, `R/run_patient_local.R`

The functions are internal to the package (`R/fct_validation.R`: `validation_masking_task()`,
`validation_run_compass()`, `validation_cnv_*()`, tuning, metrics, baselines, bootstrap) and tested
in `tests/testthat/test-validation_*.R`.
