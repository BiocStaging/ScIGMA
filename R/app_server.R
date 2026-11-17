future::plan(future::multisession, workers = 4)

#' The application server-side
#' @param input,output,session Internal parameters for {shiny}.
#'     DO NOT REMOVE.
#' @import shiny
#' @import gargoyle
#' @import future
#' @import promises
#' @noRd
app_server <- function(input, output, session) {
    # Your application server logic
    options(shiny.maxRequestSize = 2048 * 1024^2)

    # Setup async
    plan(sequential)

    nav_hide(id = "tabs_analysis_inner", target = "tab_protein")
    nav_hide(id = "tabs_analysis_inner", target = "tab_multi_omics")

    # Initialize lens object
    ScIGMA_data <- ScIGMA_object$new()

    # --------------------------------------------------------------- #
    # Initialize watchers
    init(
        "dataLoaded",
        "dnaVariant_filtered",
        "dnaVariant_selected",
        "CNV_filtered",
        "CNV_ploidy_computed",
        "CNV_ui_cnv_plot_parameters_rendered",
        "CNV_ui_cnv_plot_additionalParameters_rendered",
        "launch_umap",
        "umap_computed",
        "dna_clones_renamed",
        "compass_completed",
        "clusters_computed",
        "gating_updated",
        "protein_normalized"
    )

    on("dataLoaded", {
        # Toggle advanced tabs based on whether the uploaded data contains proteomics
        show_advanced_tabs <- FALSE
        if (ScIGMA_data$filetype == "DNA+protein") {
            show_advanced_tabs <- TRUE
        } else {
            show_advanced_tabs <- FALSE
        }

        if (show_advanced_tabs) {
            nav_show(id = "tabs_analysis_inner", target = "tab_protein")
            nav_show(id = "tabs_analysis_inner", target = "tab_multi_omics")
        } else {
            nav_hide(id = "tabs_analysis_inner", target = "tab_protein")
            nav_hide(id = "tabs_analysis_inner", target = "tab_multi_omics")
        }
    })

    mod_analysis_overview_server("analysis_overview_1", ScIGMA_data)
    mod_analysis_DNA_server("analysis_DNA_1", ScIGMA_data)
    mod_analysis_Protein_server("analysis_Protein_1", ScIGMA_data)
    mod_analysis_CNV_server("analysis_CNV_1", ScIGMA_data)
    mod_analysis_multiomics_server("analysis_multiomics_1", ScIGMA_data)
    mod_download_panel_server("download_panel_1", ScIGMA_data)
    mod_help_panel_server("help_panel_1", ScIGMA_data)
    mod_about_panel_server("about_panel_1", ScIGMA_data)
}
