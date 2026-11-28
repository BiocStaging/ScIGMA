# Masking experiment: how well COMPASS predicts hidden genotypes

Analysis mode: **exploratory**. Every number is descriptive (no test, no p-value); the
comparisons made are listed in `comparisons_log.csv`.

## Question

On the 4-cell-lines AML dataset (Zenodo 20818440, CC BY-SA 4.0, public cell lines), hide a
share of the genotypes that are known, let COMPASS predict them, compare the prediction with
the hidden call, and see how the performance changes with the share hidden.

## Design

| Item | Choice |
|---|---|
| Cells and variants | The file is filtered as the pipeline does (`validation.yml`, `filters`); the four TP53 variants of the pipeline. |
| Known genotype | A native call of the application: genotype 0, 1 or 2, depth >= 10, quality >= 30, Tapestri filter mask null, allele frequency that fits the genotype (`validation_usable_calls()`). |
| Truth | A known call that is also confident (depth >= 30, quality >= 60). Only the hidden genotypes with a confident call are judged, against that call. |
| Populations | `complete`: the cells with a known genotype at every variant (main analysis); `all`: every filtered cell (sensitivity analysis). |
| Hiding | A share `f` of the known genotypes of the population, drawn uniformly (`validation_mask_reads(type = "missing")`): REF = ALT = 0 and the native call removed. `f` = 5, 10, 20, 30, 50, 70, 90 %. |
| Replicates | 5 masks (seeds 101-105) x 2 MCMC seeds (42, 43) per population and fraction; COMPASS 4 chains x 2,000 steps, female. |
| Reference runs | `f = 0`: COMPASS judged on the confident calls it saw (agreement with its input, not a prediction). |
| Baselines | On the known genotypes left: B0 most frequent genotype of the variant, B2 genotype of the 15 nearest cells (Hamming distance over >= 2 shared variants), B3 nearest genotype profile (profiles of >= 2 % of the complete cells). A baseline may decline a genotype; COMPASS and a baseline are compared on the genotypes both answer. |
| Metrics | Balanced accuracy (mean recall over the true genotypes present: wild type is the majority class), accuracy, macro F1, multiclass MCC, kappa, weighted kappa, recall per genotype, error types (false mutant, missed mutant, zygosity), coverage (share of the judged genotypes that a method answers; a cell that COMPASS calls a doublet has no prediction). |
| Uncertainty | Spread over the 10 runs of a fraction (mean, SD, min, max) and, per run, a 95 % percentile bootstrap of the cells (1,000 resamples, seed 4001) for the balanced accuracy of COMPASS and its differences with the baselines. |

144 tasks: 2 populations x (7 fractions x 5 masks x 2 MCMC seeds + 2 reference runs).

### Why hiding acts on the reads (and what `NA` does)

COMPASS works on the allele counts REF and ALT of each cell (and the amplicon counts of its
copy-number part). `run_compass_mcmc()` turns a missing count (`NA`) into 0, so `NA` in REF and
ALT is the same as removing the reads. The native genotype matrix GT is passed to the C++ code,
which stores it but never reads it: hiding a genotype in GT alone would leave its reads to
COMPASS, i.e. the very evidence that produced the truth. The amplicon counts keep the hidden
reads: they carry the depth of the amplicon, not the allele.

## Commands

The scripts need a ScIGMA that has the validation functions (`R/fct_validation.R` of this
repository). Install it once (COMPASS loaded with `pkgload::load_all()` is compiled without
optimisation and runs about 20 times slower; `SCIGMA_SOURCE=<repository>` does that for
development only). From `reproducibility/`:

```sh
Rscript -e 'install.packages("..", repos = NULL, type = "source")'   # into the renv library
Rscript validation/R/run_local.R                   # all tasks here (about 1 to 2 h), new dated folder
Rscript validation/R/run_local.R --out=<folder>    # resume an interrupted run
Rscript validation/R/run_local.R --tasks=1,25,95   # pilot: one reference run, 20 % hidden in each population
```

On a Slurm cluster: see `sbatch_masking.sh` (one task per array index, then `30_collect.R`).
Outputs go to `results/validation/masking/<date_time>/` (ignored by git, never overwritten).

## Outputs (in the folder of a run)

| File | Content |
|---|---|
| `inputs.rds`, `counts_cells.csv`, `counts_calls.csv` | Prepared data and its counts (cells, known and confident calls per variant and genotype). |
| `calls_<task>.csv` | One row per judged genotype: truth, COMPASS, B0, B2, B3. |
| `metrics_<task>.csv`, `paired_<task>.csv`, `intervals_<task>.csv`, `summary_<task>.csv` | Per task: metrics per method, paired differences, bootstrap intervals, counts and time. |
| `summary_metrics.csv`, `summary_paired.csv`, `per_variant.csv`, `comparisons_log.csv` | Pooled tables. |
| `balanced_accuracy_vs_fraction.pdf`, `recall_by_genotype.pdf`, `compass_mutants_by_variant.pdf` | Figures; the tables above are their table view. |
| `session_info.txt`, `validation.yml`, `compass/`, `logs/` | Versions, commit and configuration of the run; COMPASS output files; logs. |

## Limits

- With four TP53 variants a line carries one or two of them (KG1 and K562 one homozygous variant,
  Raji two heterozygous ones, TOM1 none). A cell whose only mutant variant is hidden looks like a
  wild-type cell: missed mutants are expected and grow with the share hidden. This is a property
  of the panel as much as of COMPASS; `compass_mutants_by_variant.pdf` shows it. A larger panel is a
  possible next step.
- The truth is a native call, from the same reads as COMPASS: reliable but not exact. The
  confidence thresholds limit the errors of the truth; they are not removed.
- The hidden genotypes are drawn uniformly, not stratified by genotype: few homozygous genotypes
  are hidden at small fractions. The replicates and the recall per genotype show it.
- In the `all` population the cells keep their own missing genotypes; the share hidden is then
  not the share missing (both are in `summary_metrics.csv`).
- Four clonal cell lines in one experiment: the intervals describe the sampling of cells, not
  other samples (subclonal patient material).

## Files

`validation.yml` (parameters and seeds), `R/00_common.R`, `R/10_prepare.R`, `R/20_task.R`,
`R/30_collect.R`, `R/run_local.R`, `sbatch_masking.sh`. The functions are internal to the package
(`R/fct_validation.R`: `validation_masking_task()`, `validation_run_compass()`, metrics, baselines,
bootstrap) and tested in `tests/testthat/test-validation_*.R`.
