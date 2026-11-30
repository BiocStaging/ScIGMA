#!/usr/bin/env Rscript
# Screenshots of the application for the Help tab (inst/app/www/img/). The script starts the installed
# ScIGMA in a background R process, drives it in a headless Chrome (chromote) with the 4-cell-line dataset
# of the repository, and saves one PNG per figure of the Help tab at a chosen pixel density.
#
# Usage (from reproducibility/, so that the renv library is used):
#   Rscript help_screenshots/capture_help_screenshots.R [--only=1,3] [--out=<folder>] [--scale=2]
#       [--width=1400] [--port=4890] [--h5=<file>] [--compass-timeout=600] [--colors=256] [--bundle=TRUE]
# --only   numbers of the shots to save (the earlier steps they depend on are always run)
# --out    output folder (default: help_screenshots/screenshots/<date>_<time>, never overwritten)
# --scale  device pixel ratio of the capture (2 = twice the CSS pixels)
# --bundle also download the reproducibility archive of the session (Download tab) into the output folder
# --colors size of the palette of the saved PNG (default 256; 0 keeps the full-colour capture). Screenshots of a
#          user interface have few colours: 256 divides the file by 2 to 3 with no visible change (mean absolute
#          error 0.0002 on a 2,800 px capture). The palette is computed in sRGB: with the default colour space
#          of magick::image_quantize() the colours are darkened.
# Needs Chrome or Chromium, and the packages chromote, callr, jsonlite and magick, which are not in renv.lock. It was run
# from a scratch directory with the renv library on R_LIBS (the renv autoloader of reproducibility/ hides packages that are
# not in its library):  R_LIBS=<renv library> Rscript <path>/capture_help_screenshots.R
# The browser steps are those of a user (file upload, clicks on tabs and rows, confirmation of the COMPASS dialog); each wait
# has a timeout and saves timeout.png in the output folder when it expires.
# Shots (numbers and names are those of the files used by R/mod_help_panel.R):
#   1 Load and preprocess            2 SNV variant selection and heatmap   3 SNV / COMPASS tab with the tree
#   4 CNV heatmap                    5 CNV line plot                       6 Protein ridge and bar plots
#   7 scADT-seq gating               8 Protein UMAP and markers            9 UMAP gates and clustering
#   10 Multi-omics UMAP x SNV        11 Multi-omics clusters x SNV         12 Multi-omics gating x SNV
#   13 Download
# The gates of shots 7, 9 and 12 are the manual gates of the pipeline (data/manual_gates.rds, cell indices of the
# pipeline object): their cells are found again by barcode in the cells of the application (its own filters) and
# sent to the gating panel through the Plotly selection event that a lasso sends (plotly_selected); the gates are
# then created with the buttons of the panel, as a user does.
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else normalizePath("help_screenshots")
})

# ---- Arguments
args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default) {
    hit <- grep(sprintf("^--%s=", name), args, value = TRUE)
    if (length(hit) > 0L) sub(sprintf("^--%s=", name), "", hit[[1L]]) else default
}
only <- as.integer(strsplit(option("only", paste(1:13, collapse = ",")), ",", fixed = TRUE)[[1L]])
scale <- as.numeric(option("scale", "1"))
width <- as.integer(option("width", "1400"))
port <- as.integer(option("port", "4890"))
compass_timeout <- as.numeric(option("compass-timeout", "600"))
colors <- as.integer(option("colors", "256"))
h5_file <- normalizePath(option("h5", file.path(script_dir, "..", "data", "test_dataset.h5")), mustWork = TRUE)
out <- option("out", file.path(script_dir, "screenshots", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
log_lines <- character()
note <- function(...) {
    line <- paste0(...)
    message(line)
    log_lines <<- c(log_lines, line)
}
note("Output folder: ", out)

# ---- The application in a background process, the browser
app_log <- file.path(out, "app.log")
app <- callr::r_bg(
    function(port) shiny::runApp(ScIGMA::run_app(), port = port, launch.browser = FALSE),
    args = list(port = port), stdout = app_log, stderr = "2>&1", supervise = TRUE
)
on.exit(try(app$kill(), silent = TRUE), add = TRUE)
library(chromote)
browser <- ChromoteSession$new(width = width, height = 900)
on.exit(try(browser$close(), silent = TRUE), add = TRUE)

ev <- function(js) browser$Runtime$evaluate(js, returnByValue = TRUE, awaitPromise = FALSE)$result$value
wait_for <- function(js_condition, what, timeout = 60, every = 0.5) {
    started <- Sys.time()
    repeat {
        ok <- tryCatch(isTRUE(ev(js_condition)), error = function(e) FALSE)
        if (ok) return(invisible(TRUE))
        if (as.numeric(difftime(Sys.time(), started, units = "secs")) > timeout) {
            debug_file <- file.path(out, "timeout.png")
            try(browser$screenshot(debug_file), silent = TRUE)
            stop(sprintf("Timeout after %d s while waiting for: %s (screenshot: %s)", timeout, what, debug_file), call. = FALSE)
        }
        Sys.sleep(every)
    }
}
quote_js <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
click <- function(selector) ev(sprintf("(function(){var e=document.querySelector(%s); if(!e) return false; e.click(); return true})()", quote_js(selector)))
click_tab <- function(value) click(sprintf("a[data-value=\"%s\"]", value))
element_text <- function(selector) ev(sprintf("(function(){var e=document.querySelector(%s); return e ? e.innerText : ''})()", quote_js(selector)))
text_has <- function(selector, pattern) sprintf("(function(){var e=document.querySelector(%s); return !!e && /%s/.test(e.innerText)})()", quote_js(selector), pattern)

# A real mouse click at the centre of the element that `expression` (JavaScript) returns
real_click <- function(expression) {
    centre <- unlist(ev(sprintf("(function(){var e=(%s); if(!e) return null; e.scrollIntoView({block:'center'}); var r=e.getBoundingClientRect(); return [r.left+r.width/2, r.top+r.height/2]})()", expression)))
    if (length(centre) != 2L) stop("Nothing to click for: ", expression, call. = FALSE)
    browser$Input$dispatchMouseEvent(type = "mousePressed", x = centre[[1L]], y = centre[[2L]], button = "left", clickCount = 1L)
    browser$Input$dispatchMouseEvent(type = "mouseReleased", x = centre[[1L]], y = centre[[2L]], button = "left", clickCount = 1L)
    invisible(TRUE)
}
click_selector <- function(selector) real_click(sprintf("document.querySelector(%s)", quote_js(selector)))
click_text <- function(selector, text) {
    real_click(sprintf("Array.from(document.querySelectorAll(%s)).find(function(e){return e.innerText.indexOf(%s) >= 0})", quote_js(selector), quote_js(text)))
}

# Value of an input whatever its widget: virtual select, bootstrap-select picker, selectize, numeric or text
set_input <- function(id, value) {
    ev(sprintf("(function(){var el=document.getElementById(%s); var v=%s; if(!el) return 'missing';
        if (typeof el.setValue === 'function' && el.classList.contains('virtual-select')) {
            var o = (el.virtualSelect && el.virtualSelect.options) || []; var a = Array.isArray(v) ? v : [v];
            var m = a.map(function(x){var p = o.find(function(q){return String(q.value)===String(x)}) || o.find(function(q){return String(q.label)===String(x)}); return p ? p.value : x});
            el.setValue(Array.isArray(v) ? m : m[0]); return 'virtual'; }
        if (window.jQuery && jQuery(el).hasClass('selectpicker')) { jQuery(el).selectpicker('val', v); jQuery(el).trigger('change'); return 'picker'; }
        if (el.selectize) { el.selectize.setValue(v); return 'selectize'; }
        el.value = Array.isArray(v) ? v[0] : v; jQuery(el).trigger('change'); return 'plain'})()",
        quote_js(id), jsonlite::toJSON(value, auto_unbox = length(value) == 1L)))
}
# (a virtual select takes values or labels: the gates are chosen by name, their values are ids)
# Opens the accordion panel whose button holds `text` (no effect when it is open)
open_accordion <- function(text) {
    found <- ev(sprintf("(function(){var b=Array.from(document.querySelectorAll('.accordion-button')).find(function(e){return e.innerText.indexOf(%s)>=0 && e.offsetParent!==null}); if(b && b.classList.contains('collapsed')) b.click(); return !!b})()", quote_js(text)))
    # A click during the opening animation lands beside its target: wait until the panel has stopped moving
    Sys.sleep(0.5)
    wait_for("!document.querySelector('.collapsing')", paste("the opening of", text), timeout = 10)
    invisible(found)
}
# Element present and shown (not in a closed panel)
wait_visible <- function(selector, what, timeout = 60) {
    wait_for(sprintf("(function(){var e=document.querySelector(%s); return !!e && e.offsetParent!==null && e.getBoundingClientRect().height>0})()", quote_js(selector)), what, timeout = timeout)
}
# A drawn plot inside `selector`: a loaded image, a Plotly graph or an SVG
plot_drawn <- function(selector) {
    sprintf("(function(){var c=document.querySelector(%s); if(!c) return false; var i=c.querySelector('img'); if(i && i.naturalWidth>0 && i.offsetParent!==null) return true; return !!c.querySelector('.js-plotly-plot .main-svg, svg.main-svg') || (!!c.querySelector('svg') && c.offsetParent!==null)})()", quote_js(selector))
}
wait_plot <- function(selector, what, timeout = 120) wait_for(plot_drawn(selector), what, timeout = timeout)
click_nav <- function(text) real_click(sprintf("Array.from(document.querySelectorAll('a.nav-link')).find(function(e){return e.innerText.trim()===%s && e.offsetParent!==null})", quote_js(text)))

# Height still missing so that the page, or its scrolling region, shows everything
missing_height <- function() {
    ev("(function(){var delta = document.documentElement.scrollHeight - window.innerHeight;
        document.querySelectorAll('*').forEach(function(e){
            var o = getComputedStyle(e).overflowY;
            if ((o === 'auto' || o === 'scroll') && e.scrollHeight - e.clientHeight > delta) delta = e.scrollHeight - e.clientHeight;
        });
        return delta})()")
}

# Full page at `scale` times the CSS pixels: the window is made as tall as the page
full_page <- function(name) {
    # Notifications of the application (a toast covers the page corner) are closed first
    ev("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click()})")
    wait_for("document.querySelectorAll('.shiny-notification').length === 0", "the notifications to close", timeout = 20)
    height <- 900L
    for (i in 1:6) {
        browser$Emulation$setDeviceMetricsOverride(width = width, height = height, deviceScaleFactor = scale, mobile = FALSE)
        Sys.sleep(1)
        extra <- missing_height()
        if (extra <= 2) break
        height <- as.integer(height + ceiling(extra) + 4L)
    }
    ev("window.scrollTo(0, 0)")
    Sys.sleep(1)
    shot <- browser$Page$captureScreenshot(format = "png", captureBeyondViewport = FALSE)
    path <- file.path(out, paste0(name, ".png"))
    writeBin(jsonlite::base64_dec(shot$data), path)
    if (colors > 0L) {
        magick::image_write(
            magick::image_quantize(magick::image_read(path), max = colors, colorspace = "sRGB", dither = FALSE),
            path, format = "png"
        )
    }
    browser$Emulation$setDeviceMetricsOverride(width = width, height = 900L, deviceScaleFactor = 1, mobile = FALSE)
    info <- magick::image_info(magick::image_read(path))
    note(sprintf("Saved %s: %d x %d px, %.0f KB", basename(path), info$width, info$height, file.info(path)$size / 1024))
    invisible(path)
}
want <- function(number) number %in% only

# ---- Cells of the manual gates of the pipeline, as indices of the cells of the application
# The indices of data/manual_gates.rds are positions in the cells of the pipeline object (after its COMPASS run,
# which leaves its doublets out). The cells of the application are found the way the browser steps make them:
# default filters of the application, the TP53 variants, COMPASS with the defaults of the application (seeded),
# whose doublets leave the object as well.
gate_keys <- NULL
if (any(c(7L, 9L, 12L) %in% only)) {
    suppressMessages(library(ScIGMA))
    pipeline_obj <- targets::tar_read_raw("ScIGMA_obj", store = file.path(script_dir, "..", "_targets"))
    pipeline_cells <- colnames(pipeline_obj$mae[["proteins"]])
    obj <- suppressMessages(ScIGMA:::loadH5_HDF5_biocond(filepath = h5_file, sample_name = "screenshots", omic_type = "DNA+protein"))
    obj <- suppressMessages(ScIGMA:::filter_and_annotate_variants(obj, min_dp = 10, min_gq = 30, vaf_ref = 5, vaf_hom = 95, vaf_het = 30,
                                                                  min_cell_pt = 50, min_mut_cell_pt = 1))
    variants <- as.data.frame(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
    variants <- variants[variants$gene %in% "TP53" & variants$cdna %in% c("c.700T>C", "c.672+1G>A", "c.638G>A", "c.406dup"), , drop = FALSE]
    obj$variants.filtered <- variants
    ScIGMA:::build_native_clones(obj, variants)
    obj <- suppressMessages(ScIGMA:::run_compass_inference(obj, chains = 1L, chain_length = 1800L, patient_sex = "female", seed = 42L))
    app_cells <- colnames(obj$mae[["proteins"]])
    manual <- readRDS(file.path(script_dir, "..", "data", "manual_gates.rds"))
    gate_keys <- lapply(stats::setNames(names(manual$gates_list), vapply(manual$meta_list, function(m) m$name, "")), function(id) {
        keys <- match(pipeline_cells[manual$gates_list[[id]]], app_cells)
        keys[!is.na(keys)]
    })
    note("Manual gates (cells in the application): ",
         paste(sprintf("%s %d", names(gate_keys), lengths(gate_keys)), collapse = ", "),
         "; application cells ", length(app_cells), " (", nrow(variants), " TP53 variants), pipeline cells ", length(pipeline_cells))
}
# Sends the cells of a gate to the gating panel as a lasso selection, names the gate and creates it
make_gate <- function(name, parent) {
    click_text(sprintf("#%s-subsets_ui a", protein), parent)
    wait_for(sprintf("(function(){var a=Array.from(document.querySelectorAll('#%s-subsets_ui a')).find(function(e){return e.innerText.trim()===%s}); return !!a && /bold/.test(a.getAttribute('style'))})()", protein, quote_js(parent)),
             paste("the gate", parent, "to open"), timeout = 30)
    points <- lapply(seq_along(gate_keys[[name]]), function(i) list(curveNumber = 0L, pointNumber = i - 1L, key = as.character(gate_keys[[name]][[i]])))
    ev(sprintf("Shiny.setInputValue('plotly_selected-%s-gating_plot', %s, {priority: 'event'})", protein, quote_js(as.character(jsonlite::toJSON(points, auto_unbox = TRUE)))))
    wait_for(text_has(sprintf("#%s-selection_info", protein), "Selection"), paste("the selection of", name), timeout = 30)
    set_input(sprintf("%s-subset_name", protein), name)
    click_selector(sprintf("#%s-mk_subset", protein))
    wait_for(sprintf("Array.from(document.querySelectorAll('#%s-subsets_ui a')).some(function(e){return e.innerText.trim()===%s})", protein, quote_js(name)),
             paste("the gate", name), timeout = 30)
}
protein <- "analysis_Protein_1"
pipeline_cdna <- c("c.700T>C", "c.672+1G>A", "c.638G>A", "c.406dup")

# ---- Start: wait until the application listens on its port, then open it
started <- Sys.time()
repeat {
    listening <- tryCatch({
        connection <- suppressWarnings(socketConnection("127.0.0.1", port, open = "r+", timeout = 1))
        close(connection)
        TRUE
    }, error = function(e) FALSE)
    if (listening) break
    if (!app$is_alive()) stop("The application stopped: see ", app_log, call. = FALSE)
    if (as.numeric(difftime(Sys.time(), started, units = "secs")) > 120) stop("The application does not listen on port ", port, call. = FALSE)
    Sys.sleep(1)
}
invisible(browser$Page$navigate(sprintf("http://127.0.0.1:%d/", port)))
wait_for("typeof Shiny !== 'undefined' && Shiny.shinyapp && Shiny.shinyapp.isConnected()", "the application to be connected", timeout = 90)
note("ScIGMA ", as.character(packageVersion("ScIGMA")), "; dataset ", basename(h5_file),
     "; viewport ", width, " CSS px, scale ", scale, ", palette ", if (colors > 0L) colors else "full")
click_tab("analysis_tab")
Sys.sleep(1)

# ---- 1. Load the file, DNA & protein, load, filter
upload <- "analysis_overview_1-file_h5file"
object_id <- browser$Runtime$evaluate(sprintf("document.getElementById(%s)", quote_js(upload)))$result$objectId
browser$DOM$setFileInputFiles(files = list(h5_file), objectId = object_id)
wait_for(text_has(sprintf("#%s_progress", upload), "Upload complete"), "the upload of the H5 file", timeout = 120)
real_click("document.querySelector('label[for=\"analysis_overview_1-file_fileType2\"]')")
wait_for("document.getElementById('analysis_overview_1-file_fileType2').checked", "the DNA & protein button", timeout = 10)
click_selector("#analysis_overview_1-file_process")
wait_for(text_has("#analysis_overview_1-overview", "27719"), "the summary of the loaded file", timeout = 180)
wait_for("!!document.getElementById('analysis_overview_1-dna_variant_filtering')", "the preprocess card", timeout = 60)
click_selector("#analysis_overview_1-dna_variant_filtering")
wait_for(text_has("#analysis_overview_1-dnaFilterResults", "Actual number"), "the result of the filter", timeout = 180)
Sys.sleep(2)
if (want(1)) full_page("1_Load_and_process")

# ---- 2/3. SNV tab: select the TP53 variants and apply, then COMPASS
real_click("document.querySelector('a[data-value=\"tab_dna\"]')")
Sys.sleep(2)
click_text(".accordion-button", "Select DNA variants")
wait_for("!!document.querySelector('#analysis_DNA_1-variant_selection table')", "the table of variants", timeout = 60)
# Search "TP53" in the table, then click every row left (a click selects a row, as for a user)
table_id <- "#analysis_DNA_1-variant_selection"
click_selector(sprintf("%s input[type=search]", table_id))
browser$Input$insertText(text = "TP53")
wait_for(sprintf("(function(){var r=document.querySelectorAll('%s tbody tr'); return r.length>0 && Array.from(r).every(function(x){return x.innerText.indexOf('TP53')>=0})})()", table_id), "the table filtered on TP53", timeout = 30)
# Every TP53 row on one page (the table shows 5 rows a page), then a click on the rows of the four variants of the
# pipeline (reproducibility/config.yml, indels_selected), as in the Help figures
invisible(ev(sprintf("(function(){jQuery('%s table.dataTable').DataTable().page.len(100).draw(); return true})()", table_id)))
Sys.sleep(1)
n_rows <- ev(sprintf("document.querySelectorAll('%s tbody tr').length", table_id))
for (cdna in pipeline_cdna) {
    real_click(sprintf("Array.from(document.querySelectorAll('%s tbody tr')).find(function(r){return r.innerText.indexOf(%s)>=0})", table_id, quote_js(cdna)))
}
n_selected <- ev(sprintf("document.querySelectorAll('%s tbody tr.selected').length", table_id))
note("TP53 variants in the table: ", n_rows, "; selected: ", n_selected, " (", paste(pipeline_cdna, collapse = ", "), ")")
stopifnot(isTRUE(n_rows > 0), isTRUE(n_selected == length(pipeline_cdna)))
click_selector("#analysis_DNA_1-btn_filtrer")
wait_for("!!document.querySelector('a[data-value=\"compass_tab\"]') && document.querySelector('a[data-value=\"compass_tab\"]').offsetParent !== null", "the COMPASS tab", timeout = 120)
real_click("document.querySelector('a[data-value=\"compass_tab\"]')")
Sys.sleep(2)
note("COMPASS: chains ", ev("(function(){var e=document.getElementById('analysis_DNA_1-run_compass_n_chains'); return e ? e.value : null})()"),
     ", length ", ev("(function(){var e=document.getElementById('analysis_DNA_1-run_compass_length_chains'); return e ? e.value : null})()"),
     ", seed ", ev("(function(){var e=document.getElementById('analysis_DNA_1-run_compass_seed'); return e ? e.value : null})()"))
click_selector("#analysis_DNA_1-btn_run_compass")
wait_for("!!document.querySelector('.swal2-confirm')", "the confirmation of the COMPASS run", timeout = 30)
click_selector(".swal2-confirm")
wait_for("!!document.querySelector('#analysis_DNA_1-compass_tree_ui svg')", "the COMPASS tree", timeout = compass_timeout, every = 2)
Sys.sleep(3)
if (want(3)) full_page("3_SNV_COMPASS")

# ---- 2. Back to the variant selection: table filtered on TP53 and heatmap (with the COMPASS switch)
real_click("document.querySelector('a[data-value=\"Variant selection\"]')")
Sys.sleep(1)
open_accordion("Select DNA variants")
open_accordion("DNA variant heatmap")
wait_plot("#analysis_DNA_1-dna_variant_heatmap", "the DNA heatmap")
Sys.sleep(2)
if (want(2)) full_page("2_SNV_Descriptive_heatmap")

# ---- 4/5. CNV: filters, then heatmap against the clone wild type, then line plot of one clone
real_click("document.querySelector('a[data-value=\"tab_cnv\"]')")
wait_for("!!document.getElementById('analysis_CNV_1-cnv_filter_button')", "the CNV filters", timeout = 60)
click_selector("#analysis_CNV_1-cnv_filter_button")
wait_for("!!document.getElementById('analysis_CNV_1-cnv_diploidClone')", "the CNV plot parameters", timeout = 120)
set_input("analysis_CNV_1-cnv_diploidClone", "clone_03")  # all four TP53 variants wild type (TOM1)
Sys.sleep(1)
set_input("analysis_CNV_1-cnv_plotType", "Heatmap")
open_accordion("Amplicon & Cell Filters")
open_accordion("Visualization")
wait_plot("#analysis_CNV_1-dynamic_plot_container", "the CNV heatmap")
Sys.sleep(3)
if (want(4)) full_page("4_CNV_heatmap")
set_input("analysis_CNV_1-cnv_plotType", "Lineplot")
wait_for("!!document.getElementById('analysis_CNV_1-cnv_lineplot_cluster')", "the clone of the line plot", timeout = 60)
set_input("analysis_CNV_1-cnv_lineplot_cluster", "clone_02") # K562
wait_for("!!document.querySelector('#analysis_CNV_1-dynamic_plot_container .js-plotly-plot .main-svg')", "the CNV line plot", timeout = 120)
Sys.sleep(3)
if (want(5)) full_page("5_CNV_lineplot")

# ---- 6. Protein: NSP normalization and PCA, ridge and bar plots
real_click("document.querySelector('a[data-value=\"tab_protein\"]')")
wait_for(sprintf("!!document.getElementById('%s-protein_preprocess_run')", protein), "the protein panel", timeout = 60)
# NSP, as in the pipeline (the application selects DSB by default)
real_click(sprintf("Array.from(document.querySelectorAll('#%s-protein_preprocess_normMethod .btn, #%s-protein_preprocess_normMethod button, #%s-protein_preprocess_normMethod label')).find(function(e){return e.innerText.trim()==='NSP'})", protein, protein, protein))
wait_for(sprintf("(function(){var i=document.querySelector('#%s-protein_preprocess_normMethod input[value=\"NSP\"]'); return !!i && i.checked})()", protein), "the NSP button", timeout = 10)
click_selector(sprintf("#%s-protein_preprocess_run", protein))
wait_plot(sprintf("#%s-protein_ridge", protein), "the ridge plot", timeout = 300)
open_accordion("Protein bar plot")
wait_plot(sprintf("#%s-protein_bar", protein), "the bar plot", timeout = 120)
Sys.sleep(3)
if (want(6)) full_page("6_abseq_ridge_barplot")

# ---- 7. scADT-seq gating: CD34 x CD38, coloured by clone_01, the manual gates of the pipeline
real_click("document.querySelector('a[data-value=\"tab_biplot\"]')")
wait_plot(sprintf("#%s-biplot", protein), "the gating biplot", timeout = 120)
set_input(sprintf("%s-xvar", protein), "CD34")
set_input(sprintf("%s-yvar", protein), "CD38")
set_input(sprintf("%s-color_genotype", protein), "clone_01")
Sys.sleep(3)
if (!is.null(gate_keys)) {
    make_gate("Gate_1", "All")
    make_gate("Gate_2", "All")
    make_gate("Raji", "Gate_1")
    make_gate("TOM1", "Gate_1")
    make_gate("KG1", "Gate_2")
    make_gate("K562", "Gate_2")
    click_text(sprintf("#%s-subsets_ui a", protein), "All")
    Sys.sleep(2)
    click_selector(sprintf("#%s-save_to_r6", protein))
    Sys.sleep(3)
}
wait_plot(sprintf("#%s-biplot", protein), "the gating biplot", timeout = 60)
Sys.sleep(2)
if (want(7)) full_page("7_abseq_biplot_DNAproj")

# ---- 8. UMAP and the projection of the markers
real_click("document.querySelector('a[data-value=\"tab_umap\"]')")
wait_for(sprintf("!!document.getElementById('%s-run_umap_btn')", protein), "the UMAP panel", timeout = 60)
click_selector(sprintf("#%s-run_umap_btn", protein))
wait_plot(sprintf("#%s-umap_plot_build", protein), "the UMAP", timeout = 300)
open_accordion("Markers expression")
wait_for(sprintf("!!document.getElementById('%s-protein_umap_markers')", protein), "the markers selector", timeout = 60)
set_input(sprintf("%s-protein_umap_markers", protein), c("CD11b", "CD19", "CD3", "CD33", "CD34", "CD38", "CD45", "CD90", "HLA-DR"))
Sys.sleep(1)
click_selector(sprintf("#%s-protein_umap_markers_bttn", protein))
wait_plot(sprintf("#%s-umap_plot_markers", protein), "the marker UMAPs", timeout = 300)
Sys.sleep(3)
if (want(8)) full_page("8_abseq_UMAP_1")

# ---- 9. Gates projected on the UMAP, unsupervised clustering
open_accordion("scADT-seq Gating")
wait_for(sprintf("!!document.getElementById('%s-umap_clones_to_project')", protein), "the gates selector", timeout = 60)
set_input(sprintf("%s-umap_clones_to_project", protein), c("Raji", "TOM1", "KG1", "K562"))
Sys.sleep(1)
wait_visible(sprintf("#%s-project_clones_btn", protein), "the projection button")
click_selector(sprintf("#%s-project_clones_btn", protein))
wait_plot(sprintf("#%s-umap_plot_biplot_clones", protein), "the gates on the UMAP", timeout = 120)
open_accordion("Unsupervised clustering")
wait_visible(sprintf("#%s-find_clusters_btn", protein), "the clustering button")
set_input(sprintf("%s-umap_clust_resolution", protein), 0.2)
Sys.sleep(1)
click_selector(sprintf("#%s-find_clusters_btn", protein))
wait_plot(sprintf("#%s-umap_clustering_plot", protein), "the clusters", timeout = 300)
Sys.sleep(3)
if (want(9)) full_page("9_abseq_UMAP_2")

# ---- 10-12. Multi-omics
real_click("document.querySelector('a[data-value=\"tab_multi_omics\"]')")
wait_for("Array.from(document.querySelectorAll('a.nav-link')).some(function(e){return e.innerText.trim()==='Protein UMAP x SNV' && e.offsetParent!==null})", "the multi-omics tabs", timeout = 120)
# The panels of these tabs open closed: open them and wait for their own plots (hidden tabs stay "active")
multiomics <- "analysis_multiomics_1"
click_nav("Protein UMAP x SNV")
open_accordion("DNA clones")
open_accordion("DNA Variants")
wait_plot(sprintf("#%s-ptnUMAP_DNA_acc_dnaClones_plot", multiomics), "the UMAP of the clones", timeout = 180)
wait_plot(sprintf("#%s-ptnUMAP_DNA_acc_dnaVariants_plot", multiomics), "the UMAP of the variants", timeout = 180)
Sys.sleep(3)
if (want(10)) full_page("10_multiomics_umap_snv")
click_nav("UMAP Unsupervised Clusters x SNV")
Sys.sleep(2)
open_accordion("DNA clones")
open_accordion("DNA Variants")
wait_plot(sprintf("#%s-plot_clust_clones", multiomics), "the clones per cluster", timeout = 180)
wait_plot(sprintf("#%s-plot_clust_variants", multiomics), "the variants per cluster", timeout = 180)
Sys.sleep(3)
if (want(11)) full_page("11_multiomics_cluster_snv")
click_nav("scADT-seq Gating x SNV")
Sys.sleep(3)
set_input("analysis_multiomics_1-selected_gates_multiomics", c("Raji", "TOM1", "KG1", "K562"))
Sys.sleep(5)
wait_plot(sprintf("#%s-biplot_dna_distribution_plot", multiomics), "the variants per gate", timeout = 180)
wait_plot(sprintf("#%s-biplot_dna_clone_distribution_plot", multiomics), "the clones per gate", timeout = 180)
Sys.sleep(3)
if (want(12)) full_page("12_multiomics_abSeq_SNV")

# ---- 13. Download panel
real_click("document.querySelector('a[data-value=\"download_tab\"]')")
Sys.sleep(5)
if (want(13)) full_page("13_download")

# ---- Reproducibility archive of the session (--bundle): downloaded into the output folder, to rerun it with
# its reproduce.R and compare with the application
if (isTRUE(as.logical(option("bundle", "FALSE")))) {
    browser$Browser$setDownloadBehavior(behavior = "allow", downloadPath = out)
    click_selector("#download_panel_1-btn_download_reproducibility")
    started_download <- Sys.time()
    repeat {
        archives <- list.files(out, "^ScIGMA_reproducibility_.*[.]zip$", full.names = TRUE)
        if (length(archives) > 0L && file.size(archives[[1L]]) > 0) break
        if (as.numeric(difftime(Sys.time(), started_download, units = "secs")) > 120) stop("The reproducibility archive was not downloaded.", call. = FALSE)
        Sys.sleep(1)
    }
    Sys.sleep(2)
    note("Reproducibility archive: ", basename(archives[[1L]]), " (", round(file.size(archives[[1L]]) / 1024), " KB)")
}

writeLines(c(log_lines, "", capture.output(sessionInfo())), file.path(out, "capture_log.txt"))
note("Done.")
