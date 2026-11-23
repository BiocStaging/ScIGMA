# The fixture of the genotype origin (helper-synthetic.R) with what the figures
# need: a UMAP, protein clusters and gates.
#
# clusters: c1-c4 in cluster 0, c5-c8 in cluster 1; gates: G1 = c1-c5, G2 = c5-c8.
# Genotypes (COMPASS | origin) of the first two variants:
#   v1 (chr1:100:A/G): c1 WT N, c2 WT I, c3 WT N, c4 HET N, c5 HET I, c6 HET I, c7 HET N, c8 HET I
#   v2 (chr1:200:C/T): c1 WT N, c2 WT I, c3 WT I, c4 WT N, c5 WT N, c6 WT N, c7 HET N, c8 HET I
#   (N native, I imputed; c6-v1 and c3-v2 are imputed although a usable native call exists: the tree changes it)
origin_figure_object <- function(with_origin = FALSE) {
    obj <- compass_origin_object(with_origin)
    cells <- paste0("c", 1:8)
    counts <- Matrix::Matrix(
        1,
        nrow = 3,
        ncol = 8,
        sparse = TRUE,
        dimnames = list(paste0("P", 1:3), cells)
    )
    seurat <- Seurat::CreateSeuratObject(counts = counts)
    seurat$seurat_clusters <- factor(rep(c("0", "1"), each = 4), levels = c("0", "1"))
    embeddings <- matrix(
        c(1, 2, 3, 4, 5, 6, 7, 8, 8, 7, 6, 5, 4, 3, 2, 1),
        ncol = 2,
        dimnames = list(cells, c("umap_1", "umap_2"))
    )
    seurat[["umap"]] <- Seurat::CreateDimReducObject(
        embeddings = embeddings,
        key = "umap_",
        assay = "RNA"
    )
    obj$seurat_object <- seurat
    obj$dna_clone_colors <- c(
        clone_01 = "#112233", clone_02 = "#445566", clone_03 = "#778899", Missing = "#e0e0e0"
    )
    obj$protein_gates <- list(
        G1 = c("c1", "c2", "c3", "c4", "c5"),
        G2 = c("c5", "c6", "c7", "c8")
    )
    obj
}

# The figure fixture with a protein experiment and a gating tree, for the
# multi-omics tab. Gate "G1" is c1-c5 and "G2" is c5-c8 (indices into the barcodes
# of the proteins); the variants carry a gene, a protein change and a cDNA change.
origin_module_object <- function(with_origin = FALSE, with_cnv = FALSE) {
    obj <- origin_figure_object(with_origin)
    cells <- paste0("c", 1:8)
    proteins <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1:24, nrow = 3, dimnames = list(paste0("P", 1:3), cells)))
    )
    experiments <- c(
        as.list(MultiAssayExperiment::experiments(obj$mae)),
        list(proteins = proteins)
    )
    if (with_cnv) {
        # Eight amplicons on four genes; the ploidy of the clones (amplicons x clones)
        amplicon_ids <- paste0("amp", 1:8)
        experiments$amplicons <- SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = matrix(100L, nrow = 8, ncol = 8, dimnames = list(amplicon_ids, cells))),
            rowData = S4Vectors::DataFrame(
                dna_id = amplicon_ids,
                chrom = c("1", "1", "2", "2", "3", "3", "4", "4"),
                start_pos = rep(c(100, 900), 4),
                end_pos = rep(c(200, 1000), 4),
                symbol = rep(c("KIT", "NRAS", "TP53", "WT1"), each = 2),
                row.names = amplicon_ids
            )
        )
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = experiments,
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    S4Vectors::metadata(mae) <- S4Vectors::metadata(obj$mae)
    obj$mae <- mae
    selected <- obj$variants.filtered
    selected$protein <- c("p.Lys1Glu", "p.Asn2Ile", "p.Gly3Arg", "p.Cys4Tyr")
    obj$variants.filtered <- selected
    obj$protein_gating_tree <- list(
        meta_list = list(g1 = list(name = "G1", depth = 1), g2 = list(name = "G2", depth = 1)),
        gates_list = list(g1 = 1:5, g2 = 5:8)
    )
    if (with_cnv) {
        obj$ploidy.mtx <- matrix(
            c(2, 2, 2, 2, 2, 2, 2, 2, # clone_01: diploid
              2, 2, 1, 1, 2, 2, 2, 2, # clone_02: loses the second chromosome
              2, 2, 2, 2, 3, 3, 2, 2), # clone_03: gains the third
            ncol = 3,
            dimnames = list(paste0("amp", 1:8), levels(origin_clones()))
        )
        obj$cnv.active.clones <- origin_clones()
    }
    obj
}

# What a rendered plotly output holds, as text (JSON escapes "/" and the angle brackets)
widget_text <- function(widget) {
    text <- paste(unlist(widget), collapse = " ")
    text <- gsub("\\/", "/", text, fixed = TRUE)
    text <- gsub("\\u003c", "<", text, fixed = TRUE)
    text <- gsub("\\u003e", ">", text, fixed = TRUE)
    gsub("\\u0026", "&", text, fixed = TRUE)
}

# The download panel under testServer; `code` gets the environment of the module
download_flags <- c("dataLoaded", "dnaVariant_filtered", "CNV_filtered", "compass_completed", "umap_computed")
run_download <- function(obj, code) {
    shiny::testServer(
        mod_download_panel_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(download_flags))
            session$flushReact()
            code(environment())
        }
    )
}
unzip_export <- function(path) {
    dir <- tempfile("export")
    dir.create(dir)
    utils::unzip(path, exdir = dir)
    dir
}
