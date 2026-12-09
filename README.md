# ScIGMA <img src="inst/app/www/logo_hex.png" align="right" width="150"/>

![Version](https://img.shields.io/badge/version-0.99.21-blue)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Dataset DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24992360.svg)](https://doi.org/10.5281/zenodo.24992360)

- [Overview](#overview)
- [Installation](#installation)
  - [System Dependencies](#system-dependencies)
  - [Package Installation](#package-installation)
- [Quick Start](#quick-start)
  - [Protocol Overview](#protocol-overview)
- [Visualizations](#visualizations)
- [Reproducibility & Tutorial](#reproducibility--tutorial)
- [Target Domains](#target-domains)
- [Contributing and Bug Reports](#contributing-and-bug-reports)
- [Citation](#citation)
- [License](#license)

## Overview

ScIGMA (Single-cell Integrated Genomic & Multi-omics Analyzer) is an advanced R-based application designed to process, integrate, and analyze multi-modal single-cell datasets. Built for precision medicine and systems biology, the framework specializes in the simultaneous evaluation of Single Nucleotide Variants (SNVs), Copy Number Variations (CNVs), and targeted cell-surface protein expression. By resolving the technical noise inherent to single-cell sequencing and coupling genomic phylogenies with phenotypic states, ScIGMA provides a comprehensive mapping of cellular heterogeneity and clonal evolution.

### Core Capabilities
- **High-Fidelity Data Ingestion**: Native extraction and parsing of multi-assay hierarchical data formats (HDF5 / `.h5`), highly optimized for architectures such as the Mission Bio Tapestri platform.
- **Probabilistic Clonal Inference**: Implements a native `Rcpp` interface to the COMPASS C++ backend for rigorous Markov Chain Monte Carlo (MCMC) inference to resolve allele dropouts and technical missingness, reconstructing robust clonal architectures.
- **Automated Variant Annotation**: Integrated RESTful communication with the Ensembl Variant Effect Predictor (VEP) API to stratify biological consequences and map pathogenic status via ClinVar.
- **Proteogenomic Dimensionality Reduction**: Utilizes UMAP algorithms for protein space mapping and cross-projects inferred phylogenetic clones directly onto immunophenotypic spatial coordinates.

### Related tools
ScIGMA builds on earlier tools for Tapestri single-cell DNA and protein data:
COMPASS (C++; Sollier *et al.*, Nature Communications 2023, [doi:10.1038/s41467-023-40378-8](https://doi.org/10.1038/s41467-023-40378-8)), whose sampler is copied into ScIGMA with changes;
[mosaic](https://github.com/MissionBio/mosaic) (Mission Bio, Python), whose package missionbio.demultiplex is the source of the NSP normalization, translated into R;
optima (R; Pei *et al.*, Bioinformatics 2023, [doi:10.1093/bioinformatics/btad611](https://doi.org/10.1093/bioinformatics/btad611)), from which the reading of the file, the filters of the genotype calls and the CLR normalization are adapted (see `inst/COPYRIGHTS`);
scafari (R/Shiny; Wind *et al.*, Bioinformatics 2025, [doi:10.1093/bioinformatics/btaf477](https://doi.org/10.1093/bioinformatics/btaf477));
[scDNA](https://github.com/bowmanr/scDNA) (R);
and Tapestri Insights (Mission Bio's graphical software).

---

## Installation

ScIGMA is distributed as a self-contained R package containing a native C++ backend (COMPASS). Installation requires **R version >= 4.6.0** (ScIGMA was validated with Bioconductor 3.23, which needs R 4.6; the locked environment was built with R 4.6.0). Since 2026-11-25 the default Bioconductor release for R 4.6 is 3.24, which was not tested with ScIGMA: on a machine without Bioconductor, use the installation script described below, which keeps 3.23.

### System Dependencies

Before installing the package, ensure your machine has the necessary compiler tools to build the C++ objects:

- **Windows**: Install [Rtools45](https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html), the toolchain of R 4.5 and later (so also of R 4.6; there is no Rtools46).
- **macOS**: Open Terminal and run `xcode-select --install` to install the Command Line Tools.
- **Linux**: Install the build-essential tools via terminal: `sudo apt-get install build-essential r-base-dev`.

### Package Installation

Once ScIGMA is accepted into Bioconductor, install it with `BiocManager`:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("ScIGMA")
```

Until then, or to use the development version, install it from GitHub with the `remotes` package, which fetches the dependencies from CRAN and Bioconductor before compiling the C++ code locally for your CPU architecture:

```r
# Install the remotes package if missing
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

# Install directly from GitHub
remotes::install_github("pawlakG/ScIGMA", dependencies = TRUE)
```

*(Alternatively, from a local source tarball: `remotes::install_local("ScIGMA_0.99.18.tar.gz", dependencies = TRUE)`)*

#### Keeping Bioconductor 3.23 (source tarball; Windows, macOS, Linux)

[`install_ScIGMA.R`](https://github.com/pawlakG/ScIGMA/blob/reproducibility/install_ScIGMA.R), kept in the
[`reproducibility` branch](https://github.com/pawlakG/ScIGMA/tree/reproducibility) of this repository, installs ScIGMA from
its source tarball with the Bioconductor release it was validated with: it checks the R version (and, on Windows, the
presence of Rtools45), points the repositories at CRAN and Bioconductor 3.23, installs the missing dependencies from there
(binary packages on Windows and macOS), compiles ScIGMA and checks in a new R process that the package and its C++ code
load. Put the script and the tarball in the same folder, then, from a terminal in that folder:

```bash
Rscript install_ScIGMA.R ScIGMA_<version>.tar.gz
```

Add `--lib=<folder>` to install into a given library and `--dry-run=TRUE` to only list the missing dependencies. ScIGMA
needs 234 packages besides those shipped with R, including the two Ensembl annotation packages (`EnsDb.Hsapiens.v75` and
`v86`, 75 MB each), so the first installation is long. CRAN packages are taken at their current version: on 2026-12-01
the whole test suite passed with 55 packages newer than those of the validated environment (macOS). On Windows, the
package installs, compiles, loads and passes its tests on the win-builder service (R 4.6.2); the graphical interface and
the background COMPASS job were not tested there.

If the installation stops on Windows:

- *"compilation failed"* or *"make not found"*: Rtools45 is missing or was installed after R was opened; install it, restart R and run the script again.
- *"unable to move temporary installation"*: an antivirus or an open R session holds a file of the library; close other R sessions and run the script again.

---

## Quick Start

Once the package is installed, the Shiny interface and the underlying analytic engines are fully encapsulated. Launch the environment using the native package entry point:

```r
library(ScIGMA)

# Launch the interactive Shiny application
ScIGMA::run_app()
```

### Using ScIGMA from R

The steps that the application runs are also functions, so that an analysis can be scripted. The vignette
(`vignette("ScIGMA")`) runs them on the small example dataset that ships with the package:

```r
library(ScIGMA)
example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA")

obj <- read_tapestri_h5(example_file, sample_name = "example")
obj <- filter_annotate_variants(obj, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = readRDS(vep_file))
obj <- select_variants(obj, c(
    "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
    "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
))
obj <- run_compass_inference(obj, chains = 1L, chain_length = 300L, seed = 42L)
obj <- run_protein_pca(obj, norm_method = "NSP", seed = 42)
obj <- run_protein_umap(obj, seed = 42)
obj <- run_protein_clustering(obj, resolution = 0.2, seed = 42)
generate_multi_umap_dna_clones(obj)
```

### Protocol Overview

1. **Upload**: Load raw `.h5` assay matrices containing DNA variants and corresponding protein expression data. ScIGMA does not call variants: it reads the genotype calls of the Tapestri pipeline that the file holds.
2. **Pre-processing**: Define strict filtering parameters (e.g., minimum depth, VAF thresholds) to clean the genotype matrices.
3. **Inference**: Execute the COMPASS MCMC algorithms to impute missing genotypes and extract the clonal tree.
4. **Annotation**: Trigger the API module to functionally annotate selected variants against Ensembl and ClinVar.
5. **Integration**: Reduce protein dimensions, define phenotypic subpopulations, and compute the mathematical intersection between genomic clones and protein profiles.

---

## Visualizations

ScIGMA includes an intuitive graphical interface that seamlessly bridges complex bioinformatics computations with rich visualizations.

<img src="inst/app/www/img/ScIGMA_graphicalAbstract.png" align="center" width="700"/>

### 1. Probabilistic Clonal Inference
Resolve allele drop-outs and reconstruct clonal architectures using the embedded COMPASS MCMC algorithms.

<img src="inst/app/www/img/3_SNV_COMPASS.png" align="center" width="600"/>

### 2. Dimensionality Reduction & Immunophenotyping
Cluster and identify cellular subpopulations using customized normalization approaches and automated UMAP projections.

<img src="inst/app/www/img/8_abseq_UMAP_1.png" align="center" width="600"/>

### 3. Integrated Multi-omics Phenotype Mapping
Directly map underlying DNA clonal architecture onto protein-defined cellular spaces to discover genotype-to-phenotype continuous transitions.

<img src="inst/app/www/img/10_multiomics_umap_snv.png" align="center" width="600"/>

---

## Reproducibility & Tutorial

To ensure strict computational reproducibility of the manuscript figures and evaluate the method's performance, an independent `reproducibility/` module is provided in the [`reproducibility` branch](https://github.com/pawlakG/ScIGMA/tree/reproducibility) of this repository (it is not part of the R package).

### 1. Download the Test Dataset
The standardized multi-omics dataset (57.7 MB) required for execution is hosted externally on Zenodo. It is licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). 

You can download it directly via your terminal using `curl`:
```bash
curl -OJL "https://zenodo.org/records/24992360/files/4-cell-lines-AML-multiomics.dna+protein.h5?download=1"
```
Or download it manually from your browser: [Download Test Dataset (Zenodo)](https://zenodo.org/records/24992360/files/4-cell-lines-AML-multiomics.dna+protein.h5?download=1)

The *Download* tab of the application also offers this file (card "Example dataset"), before any data is loaded. The link comes from `example_dataset` in `inst/golem-config.yml`; the MD5 of the file is `d6bd55f5e4daea847f7787d9c56189b3`.

### 2. Execution Instructions (Programmatic Reproducibility)
1. Clone the `reproducibility` branch (`git clone --branch reproducibility https://github.com/pawlakG/ScIGMA.git`) and navigate to its `reproducibility/` directory.
2. The analytical pipeline is powered by `targets`. It is configured to run the full analysis and generate all figures.
3. Run the following R commands in your console:
   ```r
   renv::restore()
   targets::tar_make()
   ```

### 3. Execution Instructions (Interactive GUI Analysis)
If you prefer to manually explore the test dataset using the ScIGMA graphical user interface:
1. Ensure the `.h5` file has been downloaded using the tutorial above (or from the *Download* tab of the application).
2. Launch the application via `ScIGMA::run_app()`.
3. In the "Load and process" panel, select the downloaded `.h5` file and choose "DNA & protein" as the data type.
4. Click **Load file**. Once loaded, use the Preprocess controls to set your desired DNA filtering thresholds (e.g., Min DP=10, Min GQ=30).
5. Click **Filter Cells and DNA variants** to begin the interactive analysis.
6. Navigate through the *DNA* and *Protein* tabs to explore variants, run the COMPASS algorithm, normalize protein data, and discover multi-omics interactions.

### 4. Random seeds

Every stochastic step (COMPASS MCMC, NSP normalization, PCA, UMAP, Louvain clustering and the UMAP quality metrics) uses an explicit seed, 42 by default (`random_seed` in `inst/golem-config.yml`).

- In the application, the COMPASS tab has a *Random seed* field.
- In R, set `options(ScIGMA.seed = <integer>)` or pass `seed = <integer>` to `run_compass_inference()`, `normalize_protein_nsp()` or `run_protein_clustering()`.
- The seeds actually used are printed in the console, stored in `metadata(mae)$compass` and written, together with the session information, to `run_info.txt` in the CSV export.

A COMPASS run is reproducible for a given seed on the same platform and compiler, independently of the number of threads; bit-for-bit identity between different CPU architectures is not guaranteed.

### 5. Redo an interactive analysis outside the application

The *Download* tab gives a **reproducibility archive** (.zip) of the current session:

- `parameters.yml`: the file analysed (name, MD5, size) and every parameter set in the application (variant filters and annotation, selected variants, COMPASS chains, chain length, seed and sex, copy-number filters and reference clone, protein normalization and PCA, UMAP markers, neighbours, minimum distance and seed, clustering resolution and seed), with the seed of every stochastic step;
- `history.csv`: each step run in the session, in order, with its time and parameters;
- `gates.csv` and `gate_cells.csv`: the manual gates (name, parent, markers, log scales) and the barcodes of their cells;
- `selected_variants.csv`, `clone_names.csv`, `cell_results.csv` (clones, protein clusters and UMAP coordinates of each cell) and `session_info.txt`;
- `reproduce.R`: reruns the recorded steps with the functions of the package, in the order of the session, rebuilds the gates from their cells and compares its results with `cell_results.csv`:

```bash
Rscript reproduce.R <file.h5> [output folder]
```

The script warns when the MD5 of the file or the installed version of ScIGMA differ from those of the analysis, and when a step was recorded before a step it depends on was run again. The variant annotation calls the Ensembl VEP REST API, as the application does.

---

## Target Domains

This computational tool is specifically tailored for:
- Systems Oncology and Hematology (e.g., Multiple Myeloma, Leukemias).
- Dissection of the tumor microenvironment and intra-tumoral heterogeneity.
- Tracking of sub-clonal resistance mechanisms during therapeutic pressure.
- High-resolution biomarker discovery via paired DNA/Protein analysis.

---

## Contributing and Bug Reports

For methodological questions, or system bug reports, please use the issue tracker or contact the maintainer directly.

### Development and provenance of the code

The code copied or adapted from other projects (COMPASS, the Mission Bio package missionbio.demultiplex, optima) is listed, with its source, version and licence, in `inst/COPYRIGHTS`; each copied file names its origin.

Since November 2026, part of the code, tests and documentation was written with the assistance of an AI coding tool (Claude Code, Anthropic; models Claude Sonnet 5.5 and Claude Opus 5.5). Each of these commits carries a `Co-Authored-By` trailer that names the model. The maintainer reviewed the changes, which are checked by tests with known answers, `R CMD check` and BiocCheck, and remains responsible for the code.

---

## Citation

If you utilize ScIGMA in your research or analytical pipelines, please cite:

> Pawlak G., *et al.* (2026). ScIGMA: A computational framework for the interactive exploration of single-cell proteogenomic architecture. *In preparation*.

---

## License

This project is licensed under the GNU General Public License v3.0 (GPLv3). See the `LICENSE` file for full terms and conditions.

---

**Geoffrey Pawlak**  
PharmD, PhD in Bioinformatics & Systems Oncology  
[pawlak.geoffrey@gmail.com](mailto:pawlak.geoffrey@gmail.com)
