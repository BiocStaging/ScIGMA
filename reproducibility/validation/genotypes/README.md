# Genotype validation: how well COMPASS predicts hidden genotypes

Two experiments on the same principle (hide known genotypes, let COMPASS predict them): the masking
experiment below (share hidden from 5 to 90 %, against simple baselines) and the tuning of the chains of
COMPASS (section Tuning). Both run on the 4-cell-lines dataset (`../validation.yml`) and on a patient
(`--config=`, see `../patient/README.md`).

Analysis mode: **exploratory**. Every number is descriptive (no test, no p-value); the
comparisons made are listed in `comparisons_log.csv`.

## Question

On the 4-cell-lines AML dataset (Zenodo 20818440, CC BY-SA 4.0, public cell lines), hide a
share of the genotypes that are known, let COMPASS predict them, compare the prediction with
the hidden call, and see how the performance changes with the share hidden. The copy number of
the clones is evaluated on the same data (`../cnv/README.md`): robustness to hidden counts and
agreement with published copy numbers.

## Design

| Item | Choice |
|---|---|
| Cells and variants | The file is filtered as the pipeline does (`../validation.yml`, `filters`); the four TP53 variants of the pipeline. |
| Known genotype | A native call of the application: genotype 0, 1 or 2, depth >= 10, quality >= 30, Tapestri filter mask null, allele frequency that fits the genotype (`validation_usable_calls()`). |
| Truth | A known call that is also confident (depth >= 30, quality >= 60). Only the hidden genotypes with a confident call are judged, against that call. |
| Cells | Every filtered cell (1,313), as COMPASS sees them in the application. The subset of the cells with a known genotype at every variant (option `complete`) is not used: its result depends on its composition (see Limits). |
| Hiding | A share `f` of the known genotypes of the population, drawn uniformly (`validation_mask_reads(type = "missing")`): REF = ALT = 0 and the native call removed. `f` = 5, 10, 20, 30, 50, 70, 90 %. |
| Replicates | 5 masks (seeds 101-105) x 2 MCMC seeds (42, 43) per fraction; COMPASS 4 chains x 2,000 steps, female. |
| Reference runs | `f = 0`: COMPASS judged on the confident calls it saw (agreement with its input, not a prediction). |
| Baselines | On the known genotypes left: B0 most frequent genotype of the variant, B2 genotype of the 15 nearest cells (Hamming distance over >= 2 shared variants), B3 nearest genotype profile (profiles of >= 2 % of the complete cells). A baseline may decline a genotype; COMPASS and a baseline are compared on the genotypes both answer. |
| Metrics | Balanced accuracy (mean recall over the true genotypes present: wild type is the majority class), accuracy, macro F1, multiclass MCC, kappa, weighted kappa, recall per genotype, error types (false mutant, missed mutant, zygosity), coverage (share of the judged genotypes that a method answers; a cell that COMPASS calls a doublet has no prediction). |
| Uncertainty | Spread over the 10 runs of a fraction (mean, SD, min, max) and, per run, a 95 % percentile bootstrap of the cells (1,000 resamples, seed 4001) for the balanced accuracy of COMPASS and its differences with the baselines. |
| Per line | The hidden genotypes of the cells of each line of the labels file (below), pooled over the runs of a fraction: share of the answered genotypes that are right (an accuracy, not a balanced accuracy: a line has mostly one true genotype per variant, so the most frequent genotype B0 is trivially right on TOM1). |

72 tasks: 7 fractions x 5 masks x 2 MCMC seeds + 2 reference runs.

### Line of each cell

The line of each cell comes from `data/barcodes_lignees.csv` (columns `barcode`, `cell_line`;
1,313 barcodes: Raji 439, KG1 324, K562 273, TOM1 219, Doublet_probable 50, Indetermine 8), given by
the user on 2026-11-28, checked by MD5 (`labels` in `../validation.yml`); the data folder is not under
git. Checks made on 2026-11-28: the confident native TP53 calls agree with the labels in 1,070 of
1,076 calls; the manual protein gates of the pipeline agree for 88 % of the K562, 87 % of the KG1,
79 % of the Raji and 53 % of the TOM1 cells (Raji and TOM-1 are both B-lineage lines); where gates
and labels disagree and the DNA can decide, the DNA sides with the labels (for example the 51
TOM1-labelled cells of the Raji gate are wild type at the Raji variant in 50 of 50 calls); 26 of the
31 cells that COMPASS calls doublets are labelled Doublet_probable. How the file was made is not
recorded here.

The lines are not read off the COMPASS nodes: a node takes the cells whose line-defining TP53
call is missing when it is the largest compatible node (see Limits), so its cells are not one line.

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
Rscript validation/genotypes/R/run_local.R                   # all tasks here (about 40 min), new dated folder
Rscript validation/genotypes/R/run_local.R --out=<folder>    # resume an interrupted run
Rscript validation/genotypes/R/run_local.R --tasks=1,23      # pilot: one reference run and one run with 20 % hidden
```

On a Slurm cluster: see `sbatch_masking.sh` (one task per array index, then `30_collect.R`).
Outputs go to `results/validation/genotypes/masking/<date_time>/` (ignored by git, never overwritten).

## Outputs (in the folder of a run)

| File | Content |
|---|---|
| `inputs.rds`, `counts_cells.csv`, `counts_calls.csv` | Prepared data and its counts (cells, known and confident calls per variant and genotype). |
| `calls_<task>.csv` | One row per judged genotype: truth, COMPASS, B0, B2, B3. |
| `metrics_<task>.csv`, `paired_<task>.csv`, `intervals_<task>.csv`, `summary_<task>.csv` | Per task: metrics per method, paired differences, bootstrap intervals, counts and time. |
| `summary_metrics.csv`, `summary_paired.csv`, `per_variant.csv`, `comparisons_log.csv` | Pooled tables. |
| `per_line.csv` | Per line of the labels file, fraction, method and true genotype: judged, answered and right genotypes. |
| `balanced_accuracy_vs_fraction.pdf`, `recall_by_genotype.pdf`, `compass_mutants_by_variant.pdf`, `accuracy_by_line.pdf` | Figures; the tables above are their table view. |
| `session_info.txt`, `validation.yml`, `compass/`, `logs/` | Versions, commit and configuration of the run; COMPASS output files; logs. |

## Limits

- With four TP53 variants a line carries one or two of them (KG1 and K562 one homozygous variant,
  Raji two heterozygous ones, TOM1 none). When the only mutant variant of a cell is hidden, the
  reads left fit the wild-type node and the node of its line equally, and COMPASS gives the cell
  to the larger node: the attachment likelihood adds the log of the share of the cells of each
  node (`src/Tree.cpp`, lines 353 and 457). The prediction then follows the composition of the
  sample, not the reads. On all the cells the KG1 node (about 450 cells) is larger than the
  wild-type node (about 100): hidden KG1 genotypes are found, and hidden wild-type calls at the
  KG1 variant become false mutants. On the subset of the complete cells the order is reversed
  (wild type about 95, KG1 about 60) and so are the errors; this is why that subset is not used.
  `compass_mutants_by_variant.pdf` shows the effect. A panel where each line carries several
  variants is a possible next step.
- COMPASS infers no copy-number gain or loss on this panel (every node at 2 copies; copy-neutral
  loss of heterozygosity at TP53 only): its copy-number part separates no node here.
- The truth is a native call, from the same reads as COMPASS: reliable but not exact. The
  confidence thresholds limit the errors of the truth; they are not removed.
- The hidden genotypes are drawn uniformly, not stratified by genotype: few homozygous genotypes
  are hidden at small fractions. The replicates and the recall per genotype show it.
- The cells keep their own missing genotypes (33 % of the entries before hiding); the share
  hidden is not the share missing (both are in `summary_metrics.csv`).
- Four clonal cell lines in one experiment: the intervals describe the sampling of cells, not
  other samples (subclonal patient material).

## Tuning

Which number of chains and which chain length COMPASS needs. The grid of `tuning` in the
configuration crosses the numbers of chains (1, 2, 4, 8), the chain lengths (100 to 4,000 steps) and
six seeds: 168 runs per dataset, on the cell lines (`validation.yml`) and on the patient
(`--config=`). Every run gets the same input: the cells of the preparation, with the share
`tuning.masking.fraction` of the known genotypes hidden by one fixed mask, so that the runs differ
only by their chains.

Measured per run (`60_tuning_task.R`): the accuracy on the hidden genotypes (balanced over WT and
HET: COMPASS calls no HOM at a HET variant, see the patient results), the best-tree score of every
chain (log-likelihood + log-prior, `<prefix>_chain_scores.tsv` written by the C++ code), the imputed
genotypes, and the time and memory of COMPASS. COMPASS runs in an R process of its own
(`R/compass_process.R`, started under the time utility of the system: `/usr/bin/time -l -p` on macOS,
GNU `/usr/bin/time -v` on Linux), which gives its elapsed and CPU time (user + system, all threads),
the peak memory of the process (maximum resident set size; on macOS also the peak memory footprint)
and the memory of the process just before COMPASS (R, ScIGMA and the inputs, about 1.2 GB), so that
the memory COMPASS adds is the difference. Per configuration (`61_tuning_collect.R`): the agreement
between the runs of the six seeds (adjusted Rand index of the clones, a clone being a genotype
signature, and share of the genotypes that change), the agreement with the best-scoring run of the
grid, the mean best-tree score, the median CPU and elapsed times with their range, the CPU time per
chain step, and the peak memory (median and largest over the seeds).

Choice rule (`tuning.plateau`): among the configurations with a median ARI between seeds of at
least `min_ari`, a mean share of changed genotypes of at most `max_changed_calls`, an accuracy within
`accuracy_tolerance` of the best one, a peak memory (largest over the seeds) of at most `max_memory_mb`
and, when they are set, a mean best-tree score within `score_relative_tolerance` x |best| of the best
one and an upper chance that every chain misses the best score of at most `max_miss` (below), take the
one with the smallest `cost` (`cpu_s_median`, the median CPU time of COMPASS, or `chain_steps`); in a
tie, the smaller peak memory, then the fewer chains. No configuration on the plateau: no choice, the
tables say which condition fails.

Rule validated by the user on 2026-11-29, from the criteria limited memory, short CPU time and good
performance: `min_ari: 0.95`, `max_changed_calls: 0.01`, `accuracy_tolerance: 0.005`,
`max_memory_mb: 8192`, `cost: cpu_s_median`, without the score (`score_relative_tolerance: null`: on
the patient the highest scores are copy-number-heavy trees, less plausible and less accurate) and
without `max_miss`. It chooses 1 chain x 1,800 steps on the patient (167 s of CPU, 4.0 GB, accuracy
0.898) and 2 x 100 on the cell lines, where every configuration but 1 x 100 gives the same tree. The
earlier rules (fewest chain steps with ARI >= 0.99 and the score; then `max_miss: 0.01`) chose no
configuration on the patient.

Chance of a miss: the share of the chains whose best tree reaches the best score of the grid
(within the score tolerance), by chain length, each chain counted once (the runs of a seed share
their chains, see Limits), with its Clopper-Pearson interval; the chance that every chain of a run
of k chains misses is (1 - p)^k, and its upper bound uses the lower end of the interval. It was added
after the cell-line runs: six seeds can miss a failure rate of 20 %. On the cell lines a single chain
of 200 steps reaches the best score in 38 of 48 chains, yet the six one-chain runs of 200 steps all
did, and the rule without `max_miss` chose them (then 2 x 100, chance of a miss 0.37); with it, the
choice is 8 x 200 (7.2 s of CPU, 1.24 GB).

```sh
Rscript validation/genotypes/R/run_tuning_local.R --jobs=6                                  # cell lines
Rscript validation/genotypes/R/run_tuning_local.R --jobs=6 --config=data/patient_<id>.yml   # patient
Rscript validation/genotypes/R/run_tuning_local.R --jobs=6 --out=<folder>                   # resume
Rscript validation/genotypes/R/run_tuning_local.R --tasks=1,2,163 --jobs=3                  # pilot
```

A grid of other lengths or chains on the same input (e.g. one more length, run with a copy of the
configuration that lists only that length) is merged with an earlier grid by
`Rscript validation/genotypes/R/62_tuning_merge.R <folder> <folder> [--config=<file>]`: it checks that the
folders share the prepared input, the mask and the population, copies their runs into a new folder
(`results/validation/[<output_kind>/]genotypes/tuning_merged/<date_time>/`, the runs of the k-th folder numbered
from 1000 x (k - 1) + 1, origins in `tuning_merged_sources.csv`) with the merged configuration, and
collects it.

On a Slurm cluster: `sbatch_tuning.sh`. Outputs, in `results/validation/[<output_kind>/]genotypes/tuning/<date_time>/`:
`tuning_grid.csv` (the runs and their seeds), `tuning_metrics_<task>.csv`,
`tuning_scores_<task>.csv`, `tuning_genotypes_<task>.rds`, `compass/tuning_<task>/run_time.txt` (output of the
time utility) (per run); `tuning_runs.csv`,
`tuning_seed_pairs.csv`, `tuning_summary.csv` (one row per configuration with the conditions of the
rule and the chance that all its chains miss), `tuning_chain_convergence.csv`, `tuning_choice.txt`,
`tuning_heatmaps.pdf`, `tuning_frontier.pdf`, `tuning_runs_cpu_ram.pdf` and `runs_cpu_ram/<measure>.png` (one point
per configuration, means over its seeds: CPU time against peak memory, one page per measure (best-tree score, balanced
accuracy over WT and HET and over the three genotypes, accuracy, F1 averaged over WT and HET, recalls of WT and HET) as
colour, chains as shape, the configurations of the best mean labelled) (the tables are their table view). Measures added
after a grid was run are computed again from the saved genotypes of its runs, without COMPASS, by
`Rscript validation/genotypes/R/63_tuning_rescore.R --out=<folder> [--config=<file>]` (`tuning_extra_<task>.csv`; the script checks
that the stored accuracies are found again).

Limits: chain i of a run has the seed (seed, i), so at the same seed and length a run with more chains
holds the chains of the runs with fewer: the configurations are compared on paired chains, and the
best score cannot drop when chains are added. One mask: the accuracy describes this mask, the
masking experiment above gives its spread across masks. Times depend on the machine and on the runs
going on at the same time (`jobs` of each run; the longest runs start first, so the shortest ones end
the grid with fewer neighbours): compare configurations measured in one grid. On Apple silicon a run
may land on an efficiency core: the range over the seeds shows it. Memory is measured on the platform
of the run: on macOS COMPASS has no OpenMP and its chains run one after another; on Linux with
OpenMP they run at the same time, and the peak memory may grow with the number of chains. A run uses
two R processes (the task and COMPASS), about 2.5 GB in all; GNU time before 1.8 reported the
maximum resident set size four times too large.
