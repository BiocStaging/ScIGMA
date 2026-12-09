\name{ScIGMANews}
\title{ScIGMA News}

\section{Changes in version 0.99.22}{
  \itemize{
    \item Whole percentages (shares of native calls in the heatmap, the clone
      labels and the provenance tables) are rounded by R before they are
      written. A share that falls on an exact half, such as 5 native calls of 8
      (62.5\%), was written by the C library: "63\%" on Windows arm64, "62\%"
      elsewhere. It is now "62\%" everywhere; no other value changes.
    \item COMPASS sources: member initialiser lists in declaration order and
      parentheses in a test, which silences the compiler warnings of gcc
      under Windows. No change in behaviour.
    \item A test of the reproducibility archive no longer compares paths
      through dirname(), which rewrites the separators under Windows.
  }
}

\section{Changes in version 0.99.21}{
  \itemize{
    \item The example dataset points to version 2 of its Zenodo record (DOI
      10.5281/zenodo.24992360), which also holds the AML patient dataset of the
      manuscript. The four-cell-line file is unchanged (same MD5). The README
      badge now shows the DOI of this dataset; it showed the DOI of another
      software.
  }
}

\section{Changes in version 0.99.20}{
  \itemize{
    \item biocViews: the leaf terms of what the package does (single-cell DNA
      sequencing, somatic mutations, copy number, proteomics, clustering,
      dimension reduction, Shiny application) replace the single term
      SingleCell and the trunk Software.
  }
}

\section{Changes in version 0.99.19}{
  \itemize{
    \item The CNV heatmap names each row after its own clone. When the clones
      were not in alphabetical order, the rows were drawn in alphabetical order
      while their names kept the order of the clones, so that a row could carry
      the name of another clone (for example the flat reference profile under
      the name of a non-reference clone). Present since 0.99.5; the ploidy
      values and every number computed from them were right.
    \item Multi-omics tab: the threshold of native support of the clones
      ("Clones: native support") is a collapsible panel, closed at first,
      that keeps its state when the tab is rebuilt.
  }
}

\section{Changes in version 0.99.18}{
  \itemize{
    \item An h5 file that the user may not write (read-only permissions,
      shared or protected storage) is loaded: the reader opened the file in
      read-write mode to check which datasets it holds, and the loading
      stopped with "HDF5. File accessibility. Unable to open file". The file
      is now opened read-only, and loading never modifies it.
  }
}

\section{Changes in version 0.99.17}{
  \itemize{
    \item COMPASS no longer prints from its parallel chains: each chain keeps
      its messages, and the R session prints them once the chains have ended.
      Printing through R from the OpenMP threads could deadlock the session on
      Linux (found under R-devel, where the tests of R CMD check hung). The
      trees and clones do not change.
    \item The warning "NaNs produced" that the loess fit of the Seurat
      variable-feature step gives under R 4.7 is dropped with the other
      warnings of that fit; a "NaNs produced" from any other call is still
      shown.
    \item The Description field of the DESCRIPTION file says what the package
      does.
  }
}

\section{Changes in version 0.99.16}{
  \itemize{
    \item The code copied from other projects is credited: the C++ sampler is
      copied from COMPASS (Sollier et al. 2023; commit 8238988 of
      cbg-ethz/COMPASS, GPL-3) and the classes \code{NSP} and
      \code{ExpressionProfile} are translated from the Mission Bio package
      missionbio.demultiplex 6.8.0. The file COPYRIGHTS gives the source, the
      licence and the changes; each copied file names its origin; the authors
      of COMPASS and Mission Bio are listed in Authors@R; the About tab, the
      vignette and the README credit them.
    \item The README says which part of the code was written with the
      assistance of an AI coding tool.
    \item The help of the mutation threshold of the variant filters and
      \code{?filter_annotate_variants} say that, with the default of 10
      percent, a subclone smaller than 10 percent of the cells is not seen,
      and how to look for rare subclones.
    \item Unexpected warnings are no longer hidden: the warnings and messages
      that ScIGMA expects (number parsing, k-means convergence, plotly
      selection before the plot is drawn...) are dropped one by one, whatever
      the language of the session, and any other warning is shown.
    \item Rcpp >= 1.1.1-1.1 is required: Rcpp 1.1.1 does not build with R 4.6.
      Rcpp 1.1.2 was tested.
    \item Coding practice (BiocCheck): no more \code{<<-}, \code{1:n} or
      redundant condition text; the NSP code is indented like the rest of the
      package.
  }
}

\section{Changes in version 0.99.15}{
  \itemize{
    \item The heterozygous allele frequency threshold of the variant filters is
      labelled \dQuote{Min VAF Het}: a heterozygous call below it is set to
      missing (it was labelled as a maximum).
    \item The message of the scADT-seq UMAP tab before any gate is saved names
      the scADT-seq Gating tab.
    \item The About tab shows the installed version of the package (it showed
      1.0.0), links to the repository of the package and no longer shows a
      placeholder citation.
    \item The defaults of the variant filters are the same in the application,
      in \code{filter_annotate_variants()} and in the internal filter: those
      of the reproducibility pipeline of the manuscript (\code{min_dp} 10,
      \code{min_gq} 30, \code{vaf_ref} 5, \code{vaf_hom} 95, \code{vaf_het}
      30, \code{min_cell_pt} 10, \code{min_mut_cell_pt} 10). The application
      used \code{min_cell_pt} 50 and \code{min_mut_cell_pt} 1: with the
      defaults it now keeps at least the cells it kept before, and the variants
      that are genotyped in more than 10 percent of the cells and mutated in
      more than 10 percent of them.
    \item The help says how each threshold is applied, in the application and
      in \code{?filter_annotate_variants}; \code{min_cell_pt} also filters the
      cells.
    \item The help says that ScIGMA does not call variants (it reads the
      genotype calls of the Tapestri pipeline), explains the number of chains
      and the chain length of COMPASS and when to change them, says where a
      copy-neutral loss of heterozygosity can be seen (the COMPASS tree, not
      the CNV tab), and defines the ridge plot and the Protein Percentage
      Distribution (share of each antibody in all the antibody reads).
    \item The About tab, the README and the vignette credit the related tools
      (mosaic, optima, scafari, scDNA, Tapestri Insights) with their
      references.
    \item The ridge plot shows a choice of markers (\emph{Markers shown}; the
      first 20 of the panel by default) and its height grows with their
      number, so that panels of more than 20 antibodies stay readable;
      \code{generate_protein_ridgeplot()} takes a \code{markers} argument.
    \item \code{DESCRIPTION} declares a minimum version for every dependency
      outside base R: the lowest versions with which the test suite was run and
      passed (Bioconductor 3.23; Seurat 5.5.0 and later, for example).
    \item The About tab lists the real dependencies of the package, read from
      its \code{DESCRIPTION}, with the version installed, the minimum version
      required and whether the installed version meets it (the table was
      written by hand, with versions that were no longer those installed), and
      gives the e-mail address of the maintainer.
    \item The genotypes of the variants per protein cluster (multi-omics tab,
      \code{generate_multi_barplot_variant_genotype()}) are drawn with one
      panel per cluster on a shared frequency axis, so that the bars of two
      clusters are no longer side by side.
    \item The screenshots of the Help tab are captured again from this version,
      at twice the resolution (2,800 pixels wide).
    \item The distributions of the clones per protein cluster and per gate
      (multi-omics tab) write the percentage and the count of each bar
      vertically, on one line: the labels of neighbouring bars no longer
      overlap. The upload label of the Load tab reads \dQuote{Upload your
      H5 file}.
  }
}

\section{Changes in version 0.99.14}{
  \itemize{
    \item The steps of the analysis that the application runs are exported, for
      scripts and vignettes: \code{read_tapestri_h5()},
      \code{filter_annotate_variants()}, \code{select_variants()},
      \code{run_cnv_analysis()}, \code{run_protein_pca()},
      \code{run_protein_umap()} and \code{set_protein_gates()}.
    \item \code{filter_annotate_variants()} takes an \code{annotation} argument:
      with it the Ensembl VEP service is not contacted.
    \item Example data (\code{inst/extdata}, a subset of the public Mission Bio
      4 cell line dataset, made by \code{inst/scripts/make_example_data.R}) and
      \code{example_scigma_object()}. Every help page of an exported function
      has a runnable example.
    \item A vignette runs the whole workflow on the example data.
    \item The code adapted from the optima package (Pei, Griffard et al.,
      Bioinformatics 2023; MIT licence) is credited: the reading of the file,
      the filters of the genotype calls and the CLR normalization. Its authors
      are listed as contributors and its licence notice is in the file
      \code{COPYRIGHTS}. The help pages of the protein normalizations describe
      where the result is stored (they named fields that do not exist).
    \item The help of \code{run_cnv_analysis()} states that the native clones
      are used by default, also after COMPASS, and the vignette gives the
      evidence for the diploid reference of the example (TOM-1).
    \item The help pages are written in roxygen markdown: code is shown as code
      and the references to other functions are links.
    \item The classes \code{ScIGMA_object}, \code{ExpressionProfile} and
      \code{NSP} are documented. The placeholder \code{inst/CITATION} was
      removed: the citation is built from \code{DESCRIPTION} until the paper
      has a DOI.
    \item The default branch of the GitHub repository holds the package only: the
      reproducibility pipeline, the renv environment and the installation script
      are in the \code{reproducibility} branch.
  }
}

\section{Changes in version 0.99.13}{
  \itemize{
    \item The Download tab of the application offers the public example dataset
      (4 cell lines, DNA and protein) of Mission Bio, with its source, licence
      and checksum.
  }
}

\section{Changes in version 0.99.12}{
  \itemize{
    \item The Download tab gives a reproducibility archive: every parameter and
      seed of the session, the gates with their cells, the history of the steps,
      the results per cell and a script, \code{reproduce.R}, that runs the
      analysis again outside the application.
  }
}
