# The pre-selection zone of the overview: whitelist and interactive table.

# `code` receives the environment of the module server; `vars` are made visible in
# it (the test code is evaluated there, not in the test frame).
run_selection_module <- function(data, code, vars = list()) {
    shiny::testServer(
        mod_variant_selection_server,
        args = list(ScIGMA_data = data),
        {
            gargoyle::init("dataLoaded")
            for (name in names(vars)) assign(name, vars[[name]], envir = environment())
            # The observers run once at creation, which ignoreInit skips
            session$flushReact()
            code(environment())
        }
    )
}

test_that("the table is built from the raw data and the selection starts empty", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            table <- variant_table()
            expect_identical(nrow(table), 8L)
            expect_identical(table$gene, c(rep("NRAS", 4), rep("TP53", 3), NA))
            expect_identical(selected(), character())
            expect_identical(session$returned$ids(), character())
            expect_null(prevalence())
            # The interactive table renders, with its filters and without selection
            widget <- output$table
            expect_match(widget, "datatables|DataTables", ignore.case = TRUE)
        })
    })
})

test_that("pasted entries are added to the selection, in the order of the table", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(
                whitelist_text = "# first\nchr2:500:C/T NRAS\nNOT_A_GENE",
                add_whitelist = 1
            )
            expect_identical(
                session$returned$ids(),
                c("chr1:100:A/G", "chr1:100:A/T", "chr1:130:C/", "chr1:160:G/C", "chr2:500:C/T")
            )
            expect_identical(whitelist_report()$unmatched, "NOT_A_GENE")
            expect_identical(whitelist_report()$n_tokens, 3L)

            # A second list adds to the first
            session$setInputs(whitelist_text = "chr3:10", add_whitelist = 2)
            expect_length(session$returned$ids(), 6L)
            expect_true("chr3:10:G/A" %in% session$returned$ids())
        })
    })
})

test_that("a whitelist file is read and added", {
    data <- selection_test_object()
    path <- tempfile(fileext = ".csv")
    writeLines(c("variant_id,note", "chr2:520:G/A,x", "chr2:560:T/C,y"), path)
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(
                whitelist_file = list(name = "list.csv", datapath = whitelist_path)
            )
            expect_identical(
                session$returned$ids(),
                c("chr2:520:G/A", "chr2:560:T/C")
            )
        })
    }, vars = list(whitelist_path = path))
})

test_that("clicks in the table, 'select all filtered rows' and 'clear' change the selection", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(table_rows_selected = c(5L, 6L))
            expect_identical(session$returned$ids(), c("chr2:500:C/T", "chr2:520:G/A"))

            # The rows left after a search in the table
            session$setInputs(table_rows_all = c(1L, 2L), select_filtered = 1)
            expect_identical(
                session$returned$ids(),
                c("chr1:100:A/G", "chr1:100:A/T", "chr2:500:C/T", "chr2:520:G/A")
            )

            # The table reports an empty selection as NULL
            session$setInputs(table_rows_selected = NULL)
            expect_identical(session$returned$ids(), character())

            session$setInputs(table_rows_selected = 3L)
            session$setInputs(clear_selection = 1)
            expect_identical(session$returned$ids(), character())
        })
    })
})

test_that("the raw prevalence is computed on demand and added to the table", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            expect_false("pct_mutated" %in% names(display_table()))
            session$setInputs(compute_prevalence = 1)
            table <- display_table()
            expect_identical(table$n_genotyped[1:3], c(20, 10, 0))
            expect_identical(table$n_mutated[1:3], c(10, 2, 0))
            expect_identical(table$pct_mutated[1:3], c(50, 20, NA))
            expect_identical(table$variant_id, variant_table()$variant_id)
        })
    })
})

test_that("loading a new file clears the selection", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(whitelist_text = "NRAS", add_whitelist = 1)
            session$setInputs(compute_prevalence = 1)
            expect_length(selected(), 4L)

            gargoyle::trigger("dataLoaded")
            session$flushReact()
            expect_identical(selected(), character())
            expect_null(prevalence())
            expect_null(whitelist_report())
        })
    })
})

test_that("keep_selected is returned, and a long selection with it is flagged", {
    withr::local_options(ScIGMA.keep_selected_warning = 2)
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(keep_selected = TRUE)
            expect_true(session$returned$keep_selected())
            session$setInputs(whitelist_text = "NRAS", add_whitelist = 1)
            expect_match(output$keep_warning$html, "4 variants are selected and all of them will be kept")

            session$setInputs(keep_selected = FALSE)
            expect_false(session$returned$keep_selected())
            expect_error(output$keep_warning, class = "shiny.silent.error")
        })
    })
})

test_that("the selection can be downloaded and used again as a whitelist", {
    data <- selection_test_object()
    run_selection_module(data, function(env) {
        with(env, {
            session$setInputs(whitelist_text = "chr2:520:G/A chr1:160:G/C", add_whitelist = 1)
            downloaded <- readLines(output$download_selection)
            expect_identical(downloaded, c("chr1:160:G/C", "chr2:520:G/A"))
            expect_identical(
                parse_variant_whitelist(downloaded, variant_table())$ids,
                session$returned$ids()
            )
        })
    })
})

test_that("the prevalence button says what it computes", {
    # Line breaks of the markup do not matter
    html <- gsub("[[:space:]]+", " ", as.character(mod_variant_selection_ui("sel")))
    # The button keeps its input, with a plain label
    expect_match(
        html,
        'id="sel-compute_prevalence"[^>]*><span class="action-label">Compute prevalence</span>'
    )
    expect_false(grepl("raw prevalence", html, ignore.case = TRUE))
    # One line of help: what is added, from which data, and the base of the %
    expect_match(html, "from the raw file \\(before any filter\\)")
    expect_match(html, "the cells genotyped, the cells mutated \\(HET/HOM\\)")
    expect_match(html, "the % of genotyped cells mutated, for each variant")
})
