# Copy-number validation

Analysis mode: **exploratory**. On the 4-cell-lines dataset (`../validation.yml`, section `cnv`) and on a
patient (`../patient/README.md`).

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
Rscript validation/cnv/R/run_cnv_local.R        # 40 prepare, 41 masking, 42 reference, 43 tables and figures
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
