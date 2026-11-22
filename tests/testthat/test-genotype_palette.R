# The palette and the labels shared by the figures of genotypes.

# Colour-vision deficiencies: Machado, Oliveira and Fernandes (2009), severity 1,
# applied in linear sRGB. Distances: CIE76 in Lab (base R, no extra dependency).
cvd_matrices <- list(
    protanopia = matrix(c(0.152286, 1.052583, -0.204868, 0.114503, 0.786281, 0.099216, -0.003882, -0.048116, 1.051998), 3, byrow = TRUE),
    deuteranopia = matrix(c(0.367322, 0.860646, -0.227968, 0.280085, 0.672501, 0.047413, -0.011820, 0.042940, 0.968881), 3, byrow = TRUE),
    tritanopia = matrix(c(1.255528, -0.076749, -0.178779, -0.078411, 0.930809, 0.147602, 0.004733, 0.691367, 0.303900), 3, byrow = TRUE)
)
simulate_cvd <- function(colours, matrix) {
    to_linear <- function(x) ifelse(x <= 0.04045, x / 12.92, ((x + 0.055) / 1.055)^2.4)
    from_linear <- function(x) {
        x <- pmin(pmax(x, 0), 1)
        ifelse(x <= 0.0031308, 12.92 * x, 1.055 * x^(1 / 2.4) - 0.055)
    }
    rgb <- t(grDevices::col2rgb(colours)) / 255
    simulated <- from_linear(t(matrix %*% t(to_linear(rgb))))
    stats::setNames(grDevices::rgb(simulated[, 1], simulated[, 2], simulated[, 3]), names(colours))
}
lab_of <- function(colours) {
    lab <- grDevices::convertColor(t(grDevices::col2rgb(colours)) / 255, from = "sRGB", to = "Lab")
    rownames(lab) <- names(colours)
    lab
}
distances <- function(colours) {
    d <- as.matrix(stats::dist(lab_of(colours)))
    diag(d) <- Inf
    d
}
origin_keys <- function() {
    paste(rep(c("WT", "HET", "HOM"), each = 3), c("native", "imputed", "contradicted"), sep = " | ")
}

test_that("genotype codes become labels, and everything else is missing", {
    expect_identical(
        as.character(recode_genotype(c(0, 1, 2, 3, NA, 7, -1))),
        c("WT", "HET", "HOM", "Missing/ADO", "Missing/ADO", "Missing/ADO", "Missing/ADO")
    )
    expect_identical(levels(recode_genotype(0L)), c("WT", "HET", "HOM", "Missing/ADO"))
    # Codes given as text or as a factor are read too
    expect_identical(as.character(recode_genotype(factor(c("2", "0")))), c("HOM", "WT"))
    expect_identical(as.character(recode_genotype(c("1", "x"))), c("HET", "Missing/ADO"))
})

test_that("the palette has a colour for each genotype alone and for each genotype x origin", {
    palette <- genotype_origin_palette()
    expect_identical(names(palette), c("WT", "HET", "HOM", "Missing/ADO", origin_keys()))
    expect_true(all(grepl("^#[0-9A-F]{6}$", palette)))
    # Without the origin the figure keeps the hues of the native genotypes
    expect_identical(unname(palette[c("WT", "HET", "HOM")]), unname(palette[paste(c("WT", "HET", "HOM"), "| native")]))
    expect_identical(palette[["Missing/ADO"]], genotype_base_palette()[["Missing/ADO"]])
})

test_that("an imputed genotype is lighter and a contradicted one darker than a native one", {
    palette <- genotype_origin_palette()
    lightness <- function(colours) lab_of(colours)[, 1]
    for (genotype in c("WT", "HET", "HOM")) {
        l <- lightness(palette[paste(genotype, c("native", "imputed", "contradicted"), sep = " | ")])
        expect_gt(l[[2]], l[[1]])
        expect_lt(l[[3]], l[[1]])
    }
})

test_that("the mixing of colours is exact at its ends", {
    expect_identical(mix_colours("#0072B2", "white", 0), "#0072B2")
    expect_identical(mix_colours("#0072B2", "white", 1), "#FFFFFF")
    expect_identical(mix_colours("#0072B2", "black", 1), "#000000")
    expect_identical(mix_colours(c("#000000", "#FFFFFF"), "#FF0000", 0.5), c("#800000", "#FF8080"))
    expect_identical(unname(genotype_origin_palette(tint = 1)[c("WT | imputed", "HOM | imputed")]), c("#FFFFFF", "#FFFFFF"))
    expect_identical(unname(genotype_origin_palette(shade = 0)["HET | contradicted"]), "#E69F00")
})

test_that("the keys stay distinguishable, also with colour-vision deficiencies", {
    palette <- genotype_origin_palette()
    keys <- palette[c(origin_keys(), "Missing/ADO")]

    # Normal vision: no two keys are close; within a genotype the three origins are far apart
    expect_gt(min(distances(keys)), 20)
    within_genotype <- function(colours) {
        d <- distances(colours)
        min(vapply(c("WT", "HET", "HOM"), function(genotype) {
            own <- paste(genotype, c("native", "imputed", "contradicted"), sep = " | ")
            min(d[own, own])
        }, numeric(1)))
    }
    expect_gt(within_genotype(keys), 20)

    for (deficiency in names(cvd_matrices)) {
        simulated <- simulate_cvd(keys, cvd_matrices[[deficiency]])
        expect_gt(min(distances(simulated)), 9) # all keys
        expect_gt(within_genotype(simulated), 15) # origins of one genotype
    }
    # The three genotypes alone, the base colours that figures without origin use
    base <- palette[c("WT", "HET", "HOM", "Missing/ADO")]
    expect_gt(min(distances(base)), 30)
    for (deficiency in names(cvd_matrices)) {
        expect_gt(min(distances(simulate_cvd(base, cvd_matrices[[deficiency]]))), 11)
    }
})

test_that("the key of a genotype x origin follows the order of the legend", {
    genotype <- c("HOM", "WT", "HET", "Missing/ADO", "WT", NA, "HET")
    origin <- c("contradicted", "native", "imputed", "native", "imputed", "imputed", "not inferred")
    key <- genotype_origin_key(genotype, origin)
    expect_identical(levels(key), c(origin_keys(), "Missing/ADO"))
    expect_identical(
        as.character(key),
        c("HOM | contradicted", "WT | native", "HET | imputed", "Missing/ADO", "WT | imputed", "Missing/ADO", NA)
    )
    # Without origin: the genotypes alone
    plain <- genotype_origin_key(genotype, NULL)
    expect_identical(levels(plain), c("WT", "HET", "HOM", "Missing/ADO"))
    expect_identical(as.character(plain)[1:5], c("HOM", "WT", "HET", "Missing/ADO", "WT"))
    # Every level has a colour
    expect_true(all(levels(key) %in% names(genotype_origin_palette())))
    expect_true(all(levels(plain) %in% names(genotype_origin_palette())))
})

test_that("the caption says where the genotypes come from", {
    obj <- compass_origin_object()
    # 21 native, 9 imputed, 2 contradicted out of 32 calls: 66 %, 28 %, 6 %
    expect_identical(
        genotype_source_caption(obj),
        "Genotypes: COMPASS (native 66%, imputed 28%, contradicted 6% of 32 calls; 4 variants)"
    )
    # For chosen cells and variants: c1 and c8 on v1 and v2: native 2, imputed 2 of 4 calls
    expect_identical(
        genotype_source_caption(obj, cells = c("c1", "c8"), variants = origin_variant_ids()[1:2]),
        "Genotypes: COMPASS (native 50%, imputed 50%, contradicted 0% of 4 calls; 2 variants)"
    )
    # One variant; a variant that COMPASS was not given counts for nothing
    expect_match(genotype_source_caption(obj, variants = origin_variant_ids()[c(1, 5)]), "; 1 variant)", fixed = TRUE)
    expect_identical(
        genotype_source_caption(obj, variants = origin_variant_ids()[5]),
        "Genotypes: COMPASS (no inferred call)"
    )
    # Native figures, and objects without COMPASS
    expect_identical(genotype_source_caption(obj, use_compass = FALSE), "Genotypes: native calls (no imputation)")
    expect_identical(genotype_source_caption(ScIGMA_object$new()), "Genotypes: native calls (no imputation)")
})
