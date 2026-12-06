#' Version of the installed package, as the About tab shows it
#'
#' @return A character string, such as "0.99.15".
#' @noRd
scigma_version_label <- function() {
    as.character(utils::packageVersion("ScIGMA"))
}

#' Dependencies of the installed package, with their versions
#'
#' Reads the `Imports` and `LinkingTo` of the DESCRIPTION of the installed
#' ScIGMA, so that the About tab lists the real dependencies: for each one the
#' version installed, the minimum version that ScIGMA requires, whether the
#' installed version meets it, its source and its title.
#'
#' @return A data frame with the columns `Package`, `Installed`, `Minimum`,
#'   `Status` ("OK", "Below minimum", "Not installed" or "" when no minimum is
#'   required and the package is installed), `Source` and `Title`.
#' @noRd
scigma_dependency_table <- function() {
    description <- utils::packageDescription("ScIGMA")
    entries <- unlist(lapply(c("Imports", "LinkingTo"), function(field) {
        value <- description[[field]]
        if (is.null(value)) character() else strsplit(gsub("\\s+", " ", value), ",")[[1]]
    }))
    entries <- trimws(entries)
    entries <- entries[nzchar(entries)]
    package <- trimws(sub("\\(.*$", "", entries))
    minimum <- ifelse(grepl(">=", entries), trimws(sub(".*>=\\s*([^)]+)\\).*", "\\1", entries)), NA_character_)
    keep <- !duplicated(package)
    package <- package[keep]
    minimum <- minimum[keep]
    base_packages <- rownames(utils::installed.packages(priority = "base"))
    rows <- lapply(seq_along(package), function(i) {
        p <- package[i]
        installed <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
        pkg_description <- if (is.na(installed)) NULL else utils::packageDescription(p)
        source <- if (p %in% base_packages) {
            "Base R"
        } else if (!is.null(pkg_description$biocViews)) {
            "Bioconductor"
        } else if (!is.null(pkg_description$Repository)) {
            pkg_description$Repository
        } else {
            "Other"
        }
        title <- if (is.null(pkg_description$Title)) "" else gsub("\\s+", " ", pkg_description$Title)
        data.frame(
            Package = p,
            Installed = if (is.na(installed)) "" else installed,
            Minimum = if (is.na(minimum[i])) "" else minimum[i],
            Status = dependency_status(installed, minimum[i]),
            Source = source,
            Title = title,
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

#' Whether an installed version meets a minimum version
#'
#' @param installed Installed version (a string) or `NA` when not installed.
#' @param minimum Minimum version (a string) or `NA` when none is required.
#' @return "Not installed", "Below minimum", "OK", or "" (installed, no minimum).
#' @noRd
dependency_status <- function(installed, minimum) {
    if (is.na(installed)) {
        return("Not installed")
    }
    if (is.na(minimum)) {
        return("")
    }
    if (package_version(installed) >= package_version(minimum)) "OK" else "Below minimum"
}

#' The dependency table of the About tab, as Markdown
#'
#' @param table The result of `scigma_dependency_table()`.
#' @return A Markdown table, one row per dependency.
#' @noRd
scigma_dependency_markdown <- function(table = scigma_dependency_table()) {
    cell <- function(x) gsub("|", "/", x, fixed = TRUE)
    rows <- sprintf(
        "|%s|%s|%s|%s|%s|%s|",
        cell(table$Package), cell(table$Installed), cell(table$Minimum),
        cell(table$Status), cell(table$Source), cell(table$Title)
    )
    paste(c(
        "|Package|Installed|Minimum required|Status|Source|Title|",
        "|:---|:---|:---|:---|:---|:---|",
        rows
    ), collapse = "\n")
}

#' about_panel UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_about_panel_ui <- function(id) {
    ns <- NS(id)
    tagList(
        bslib::card(
            bslib::card_header(
                class = "bg-primary text-white",
                shiny::tagList(shiny::icon("info-circle"), " About ScIGMA")
            ),
            bslib::card_body(
                shiny::markdown("
### ScIGMA: an open-source application for genotype and scADT-seq implementation for scDNA-seq data


Geoffrey Pawlak<sup>1,2,*</sup>, Benjamin Podvin<sup>2,3,*</sup>, Claude Preudhomme<sup>2,3</sup>, Salomon Manier<sup>2,4</sup>, Nicolas Duployez<sup>2,3</sup>, Augustin Boudry<sup>2,3</sup>

<sup>1</sup> **University of Lille**, ULR 2694 METRICS, Lille, France<br>
<sup>2</sup> **PERSTIM**, University of Lille, INSERM, CHU Lille, CNRS, Institut Pasteur of Lille, U1366-UMR9020 - CRCLille - Cancer Research Center of Lille, F-59000 Lille, France<br>
<sup>3</sup> **Laboratory of Hematology**, Lille University Hospital, Lille, France<br>
<sup>4</sup> **Department of Clinical Hematology**, Lille University Hospital, Lille, France<br>
<sup>*</sup> *These authors contributed equally.*

---

#### How to Cite
**Pawlak G., Podvin B., et al.** *ScIGMA: an open-source application for genotype and scADT-seq implementation for scDNA-seq data.* Manuscript under review.

---

#### Related tools
ScIGMA builds on earlier tools for Tapestri single-cell DNA and protein data:

* **COMPASS**, a C++ program (Sollier E, Kuipers J, Takahashi K, Beerenwinkel N, Jahn K. Nature Communications 2023;14:4921, doi:10.1038/s41467-023-40378-8). The C++ sampler of ScIGMA is copied from it, with changes (see the file COPYRIGHTS of the package).
* **mosaic** (Mission Bio), a Python package: <a href='https://github.com/MissionBio/mosaic' target='_blank'>github.com/MissionBio/mosaic</a>. The NSP normalization of ScIGMA is translated from missionbio.demultiplex, a Mission Bio package that mosaic depends on (see the file COPYRIGHTS of the package).
* **optima**, an R package (Pei D, Griffard R, *et al.* Bioinformatics 2023;39(10):btad611, doi:10.1093/bioinformatics/btad611). The reading of the file, the filters of the genotype calls and the CLR normalization of ScIGMA are adapted from it (see the file COPYRIGHTS of the package).
* **scafari**, an R/Shiny application for the interactive analysis of variants and copy number (Wind SM, Reinkens T, Behrens YL, Sandmann S. Bioinformatics 2025;41(9), doi:10.1093/bioinformatics/btaf477).
* **scDNA**, an R package for Tapestri data, including protein data: <a href='https://github.com/bowmanr/scDNA' target='_blank'>github.com/bowmanr/scDNA</a>.
* **Tapestri Insights**, the graphical software of Mission Bio.

---

#### Core Dependencies & Libraries
ScIGMA relies on a robust ecosystem of R packages for single-cell multi-omics integration and visualization. The table
lists the packages that ScIGMA imports, with the version installed here and the minimum version that ScIGMA requires.
                "),
                bslib::accordion(
                    id = ns("libraries_accordion"),
                    open = FALSE,
                    bslib::accordion_panel(
                        title = "View detailed package dependencies",
                        icon = shiny::icon("cubes"),
                        shiny::div(
                            style = "max-height: 400px; overflow-y: auto; font-size: 0.85em;",
                            shiny::markdown(scigma_dependency_markdown())
                        )
                    )
                ),
                shiny::markdown(sub("{{version}}", scigma_version_label(), fixed = TRUE, x = "
---

#### Contact & Support
For questions, bug reports, or feature requests, please contact:

**Dr. Geoffrey Pawlak**
METRICS, Lille University Hospital
1 Place de Verdun, 59000 Lille, France
**E-mail:** [pawlak.geoffrey@gmail.com](mailto:pawlak.geoffrey@gmail.com)

The source code is publicly available under the GPL-3 license. For bug reports or feature requests, please use our GitHub issue tracker.
**GitHub Repository:** <a href='https://github.com/pawlakG/ScIGMA' target='_blank'>https://github.com/pawlakG/ScIGMA</a>

---

    #### Application version

**Version:** {{version}}

---

#### License
This software is released under the **GNU General Public License v3.0 (GPL-3)**. It is an open-source application intended for the scientific community. This 'copyleft' license guarantees your freedom to share and change all versions of the program, and ensures that any derived works must also remain free and open-source.


                "))
            )
        )
    )
}

#' about_panel Server Functions
#'
#' @noRd
mod_about_panel_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns
    })
}
