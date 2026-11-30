# Patient validation

Analysis mode: **exploratory**.

The same experiments run on a patient file, with the bulk results of the patient as the reference.
Patient data never enter the repository: the file, its configuration (a copy of
`patient.example.yml` in the git-ignored `reproducibility/data/` folder) and the results (`results/`) stay outside
git. Every script takes the configuration with `--config=<file>`.

| Step | Script | What it gives |
|---|---|---|
| Preparation | `R/50_patient_prepare.R` | Sex inferred from germline heterozygous chrX variants (none: male; at least three: female; one or two: undetermined, as they can be artefacts), to be confirmed with the clinical record, then written to `compass.patient_sex`; presence of the bulk variants; pseudobulk allele frequencies (reads pooled over the cells) against the bulk ones; pseudobulk copy number of the mutated cells against the wild-type cells of the patient, by gene and by arm (chr11 arms on hg19), with a bootstrap of the cells. No COMPASS run, no online call. |
| Single cell | `R/51_patient_singlecell.R` | The steps of the application: pre-selection of the bulk variants and quality filters, annotation (`annotation: vep` is online, as in the application), clones of the native calls, COMPASS (clones, imputed genotypes, tree), proteins (normalization, UMAP, clusters), copy number of the clones against the clone wild type at every variant. Sub-populations with their genotypes, sizes and native share; allele frequencies of the bulk, the pseudobulk and the clones; phenotype of the clones (median z-score of each marker; share of the cells positive for one marker and negative for another, e.g. CD34+ CD38-, with thresholds from a two-component Gaussian mixture of each marker, exploratory); clones by protein cluster; the ScIGMA object as RDS. |
| Genotypes | `../genotypes/R/run_local.R` | The masking experiment of `../genotypes/README.md` on the patient cells (`masking` of the configuration; the MCMC seeds give identical predictions, so one seed is enough). |
| Copy number | `../cnv/R/run_cnv_local.R` | Robustness of the per-clone profile to hidden counts; `cnv.identity: native` uses the clones of the native calls, the clone wild type at every variant as reference, clones of fewer than `cnv.min_clone_cells` cells left out. No published reference for a patient (step 42 skipped). |
| All | `R/run_patient_local.R` | The four steps; stops after the preparation while the sex is not set. |

Two scripts that open the same HDF5 file at the same time can fail with "Unable to open file"
(HDF5 file locking); `run_patient_local.R` runs them one after another. To run several at once,
set `HDF5_USE_FILE_LOCKING=FALSE` (the file is only read).

Limits of the patient analysis: the bulk is another measure (another technology, possibly another
sample); a region absent from the panel cannot be checked (the copy number of a gene without
amplicon is not measured); the copy-number reference is internal (the wild-type cells of the
patient); the COMPASS clones carry the node-size prior described in `../genotypes/README.md` (Limits), the clones of the native
calls do not but hold only the cells with every call known; a sex inferred from few chrX variants is
weak evidence.
