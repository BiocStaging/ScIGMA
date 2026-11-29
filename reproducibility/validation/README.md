# Masking experiment: how well COMPASS predicts hidden genotypes

Analysis mode: **exploratory**. Every number is descriptive (no test, no p-value); the
comparisons made are listed in `comparisons_log.csv`.

## Question

On the 4-cell-lines AML dataset (Zenodo 20818440, CC BY-SA 4.0, public cell lines), hide a
share of the genotypes that are known, let COMPASS predict them, compare the prediction with
the hidden call, and see how the performance changes with the share hidden. The copy number of
the clones is evaluated on the same data (section Copy number): robustness to hidden counts and
agreement with published copy numbers.

## Design

| Item | Choice |
|---|---|
| Cells and variants | The file is filtered as the pipeline does (`validation.yml`, `filters`); the four TP53 variants of the pipeline. |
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
the user on 2026-11-28, checked by MD5 (`labels` in `validation.yml`); the data folder is not under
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
Rscript validation/R/run_local.R                   # all tasks here (about 40 min), new dated folder
Rscript validation/R/run_local.R --out=<folder>    # resume an interrupted run
Rscript validation/R/run_local.R --tasks=1,23      # pilot: one reference run and one run with 20 % hidden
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

## Copy number

COMPASS infers no copy-number change on this panel, so the copy number evaluated is the one of
the CNV tab: the profile of each clone, twice the ratio of its counts to those of a reference
clone after each cell has been scaled by its median ratio (`process_cnv_to_clonal_profile()`).

| Item | Choice |
|---|---|
| Counts and cells | The amplicons and cells kept by the CNV filters of the pipeline (`cnv.filters`: completeness 50 %, depth 10, mean depth 10). |
| Clones | The lines of the labels file (`cnv.identity: labels`); Doublet_probable and Indetermine left out. Reference: TOM1 (no TP53 variant), as in the pipeline. One COMPASS run on all the cells (seed 42) names its nodes after their TP53 genotypes (`cnv.lines`) and is crossed with the labels (`cnv_identity_crossing.csv`); `cnv.identity: compass` would use those nodes instead. |
| Robustness (masking) | `entries`: a share of the amplicon counts set to missing (the CNV functions leave missing counts out of their medians); `cells`: a share of the cells of each clone removed (one cell at least kept). 5 to 90 %, 10 seeds (101-110). The clones are those of the full data. Truth: the profile of the full data, so this measures stability, not accuracy. |
| Accuracy | Copy ratios published by DepMap 24Q4 (CC BY 4.0; default DNA profile of each line, GATK copy-ratio segments, hg38), placed on the genes of the panel (GRCh38, EnsDb.Hsapiens.v86) and turned into the copy numbers that the CNV tab should find against TOM1 (`validation_cnv_expected()`). The files are checked by MD5. Main comparison: copy number by gene and line; independent of the reference line: centred log2 ratios between two lines. |
| Metrics | Mean absolute error, RMSE, largest error, Pearson (also on log2) and Spearman correlations, states (loss < 1.5 < neutral < 2.5 < gain: agreement and kappa); the reference line is left out (2 by construction). |
| Uncertainty | Masking: spread over the 10 seeds. Accuracy: bootstrap of the cells inside each line, reference line included (1,000 resamples, seed 4001). |

Commands, from `reproducibility/` (internet access is needed for the DepMap files):

```sh
Rscript validation/R/run_cnv_local.R        # 40 prepare, 41 masking, 42 reference, 43 tables and figures
```

Outputs, in `results/validation/cnv/<date_time>/`: `cnv_profile_full.csv`, `cnv_counts.csv`, `cnv_identity_crossing.csv`,
`cnv_masking_runs.csv`, `cnv_masking_summary.csv`, `cnv_masking_genes.csv`, `cnv_reference.csv`,
`cnv_reference_genes.csv`, `cnv_reference_source.txt`, `cnv_accuracy.csv`, `cnv_accuracy_pairs.csv`,
`cnv_pair_ratios.csv`, `cnv_accuracy_intervals.csv`, `cnv_comparisons_log.csv`, the figures
`cnv_masking_mae.pdf`, `cnv_masking_state_agreement.pdf`, `cnv_accuracy_depmap.pdf`,
`cnv_accuracy_pairs.pdf`, and `depmap/` (the downloaded files).

Limits of the copy-number evaluation:

- The published copy ratios come from other vials of the lines and another technology (whole
  genome or exome against amplicons); the lines may have drifted between the two.
- One value per gene, 18 genes and 3 lines: few points, descriptive only.
- The expected copy numbers assume that the read count of an amplicon is proportional to its
  copy number; the reference line is TOM1, whose own changes enter the ratios (the ratios between
  lines do not depend on it).
- The masking hides counts at random; real missing counts follow the depth of the amplicons.

## Patient

The same experiments run on a patient file, with the bulk results of the patient as the reference.
Patient data never enter the repository: the file, its configuration (a copy of
`patient.example.yml` in the git-ignored `../data/` folder) and the results (`results/`) stay outside
git. Every script takes the configuration with `--config=<file>`.

| Step | Script | What it gives |
|---|---|---|
| Preparation | `R/50_patient_prepare.R` | Sex inferred from germline heterozygous chrX variants (none: male; at least three: female; one or two: undetermined, as they can be artefacts), to be confirmed with the clinical record, then written to `compass.patient_sex`; presence of the bulk variants; pseudobulk allele frequencies (reads pooled over the cells) against the bulk ones; pseudobulk copy number of the mutated cells against the wild-type cells of the patient, by gene and by arm (chr11 arms on hg19), with a bootstrap of the cells. No COMPASS run, no online call. |
| Single cell | `R/51_patient_singlecell.R` | The steps of the application: pre-selection of the bulk variants and quality filters, annotation (`annotation: vep` is online, as in the application), clones of the native calls, COMPASS (clones, imputed genotypes, tree), proteins (normalization, UMAP, clusters), copy number of the clones against the clone wild type at every variant. Sub-populations with their genotypes, sizes and native share; allele frequencies of the bulk, the pseudobulk and the clones; phenotype of the clones (median z-score of each marker; share of the cells positive for one marker and negative for another, e.g. CD34+ CD38-, with thresholds from a two-component Gaussian mixture of each marker, exploratory); clones by protein cluster; the ScIGMA object as RDS. |
| Genotypes | `R/run_local.R` | The masking experiment above on the patient cells (`masking` of the configuration; the MCMC seeds give identical predictions, so one seed is enough). |
| Copy number | `R/run_cnv_local.R` | Robustness of the per-clone profile to hidden counts; `cnv.identity: native` uses the clones of the native calls, the clone wild type at every variant as reference, clones of fewer than `cnv.min_clone_cells` cells left out. No published reference for a patient (step 42 skipped). |
| All | `R/run_patient_local.R` | The four steps; stops after the preparation while the sex is not set. |

Two scripts that open the same HDF5 file at the same time can fail with "Unable to open file"
(HDF5 file locking); `run_patient_local.R` runs them one after another. To run several at once,
set `HDF5_USE_FILE_LOCKING=FALSE` (the file is only read).

Limits of the patient analysis: the bulk is another measure (another technology, possibly another
sample); a region absent from the panel cannot be checked (the copy number of a gene without
amplicon is not measured); the copy-number reference is internal (the wild-type cells of the
patient); the COMPASS clones carry the node-size prior described above, the clones of the native
calls do not but hold only the cells with every call known; a sex inferred from few chrX variants is
weak evidence.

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
`accuracy_tolerance` of the best one, a mean best-tree score within `score_relative_tolerance` x |best|
of the best one and, when `max_memory_mb` is set, a peak memory (largest over the seeds) within that
limit, take the one with the smallest `cost`: `cpu_s_median` (median CPU time of COMPASS, the default
since the user asked on 2026-11-28 that time and memory decide) or `chain_steps` (chains x length, the
first rule); in a tie, the smaller peak memory, then the fewer chains. With `max_miss`, the upper
chance that every chain of a run misses the best score must also stay within that limit (below).
No configuration on the plateau: no choice, the tables say which condition fails. Values set by the
user on 2026-11-28, after the cell-line runs and before the patient runs: `cost: cpu_s_median`,
`max_miss: 0.01`, `max_memory_mb: 8192`.

Chance of a miss: the share of the chains whose best tree reaches the best score of the grid
(within the score tolerance), by chain length, each chain counted once (the runs of a seed share
their chains, see Limits), with its Clopper-Pearson interval; the chance that every chain of a run
of k chains misses is (1 - p)^k, and its upper bound uses the lower end of the interval. It was added
after the cell-line runs: six seeds can miss a failure rate of 20 %. On the cell lines a single chain
of 200 steps reaches the best score in 38 of 48 chains, yet the six one-chain runs of 200 steps all
did, and the rule without `max_miss` chose them (then 2 x 100, chance of a miss 0.37); with it, the
choice is 8 x 200 (7.2 s of CPU, 1.24 GB).

```sh
Rscript validation/R/run_tuning_local.R --jobs=6                                  # cell lines
Rscript validation/R/run_tuning_local.R --jobs=6 --config=data/patient_<id>.yml   # patient
Rscript validation/R/run_tuning_local.R --jobs=6 --out=<folder>                   # resume
Rscript validation/R/run_tuning_local.R --tasks=1,2,163 --jobs=3                  # pilot
```

A grid of other lengths or chains on the same input (e.g. one more length, run with a copy of the
configuration that lists only that length) is merged with an earlier grid by
`Rscript validation/R/62_tuning_merge.R <folder> <folder> [--config=<file>]`: it checks that the
folders share the prepared input, the mask and the population, copies their runs into a new folder
(`results/validation/[<output_kind>/]tuning_merged/<date_time>/`, the runs of the k-th folder numbered
from 1000 x (k - 1) + 1, origins in `tuning_merged_sources.csv`) with the merged configuration, and
collects it.

On a Slurm cluster: `sbatch_tuning.sh`. Outputs, in `results/validation/[<output_kind>/]tuning/<date_time>/`:
`tuning_grid.csv` (the runs and their seeds), `tuning_metrics_<task>.csv`,
`tuning_scores_<task>.csv`, `tuning_genotypes_<task>.rds`, `compass/tuning_<task>/run_time.txt` (output of the
time utility) (per run); `tuning_runs.csv`,
`tuning_seed_pairs.csv`, `tuning_summary.csv` (one row per configuration with the conditions of the
rule and the chance that all its chains miss), `tuning_chain_convergence.csv`, `tuning_choice.txt`,
`tuning_heatmaps.pdf`, `tuning_frontier.pdf` and `tuning_runs_cpu_ram.pdf`/`.png` (one point per run: CPU time
against peak memory, accuracy as colour and size, chains as shape) (the tables are their table view).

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

## Files

`validation.yml` (parameters and seeds), `R/00_common.R`, `R/10_prepare.R`, `R/20_task.R`,
`R/30_collect.R`, `R/run_local.R`, `sbatch_masking.sh` (genotypes); `R/40_cnv_prepare.R`,
`R/41_cnv_masking.R`, `R/42_cnv_reference.R`, `R/43_cnv_collect.R`, `R/run_cnv_local.R` (copy
number); `patient.example.yml`, `R/50_patient_prepare.R`, `R/51_patient_singlecell.R`,
`R/run_patient_local.R` (patient); `R/60_tuning_task.R`, `R/compass_process.R`, `R/61_tuning_collect.R`,
`R/run_tuning_local.R`, `R/62_tuning_merge.R`, `sbatch_tuning.sh` (tuning). The functions are internal to the package
(`R/fct_validation.R`: `validation_masking_task()`,
`validation_run_compass()`, `validation_cnv_*()`, metrics, baselines, bootstrap) and tested in
`tests/testthat/test-validation_*.R`.
