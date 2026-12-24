# The first two guides share a target. The last is a non-targeting control.
annotated_screen <- function(ids = paste0("bc", 1:6)) {
    response <- rbind(r1 = 1:6, r2 = c(3, 0, 5, 0, 2, 3))
    counts <- rbind(
        g1 = c(3, 0, 1, 0, 1, 3),
        g2 = c(2, 0, 4, 0, 0, 2),
        nt = c(0, 5, 0, 6, 8, 0)
    )
    colnames(response) <- colnames(counts) <- ids
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = counts, detected = counts > 0),
        rowData = S4Vectors::DataFrame(
            grna_target = c("A", "A", "non-targeting"),
            spacer = c("AC", "TT", "CG")
        ),
        metadata = list(library = "test")
    )
    SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response, logcounts = log1p(response)),
        rowData = S4Vectors::DataFrame(gene_name = c("MT-A", "B")),
        colData = S4Vectors::DataFrame(
            batch = rep(c("x", "y"), 3),
            donor = rep(1:3, each = 2),
            response_n_umis = rep(-1, 6)
        ),
        altExps = list(grna = guides, protein = guides),
        reducedDims = list(PCA = matrix(1:12, ncol = 2)),
        metadata = list(study = "test")
    )
}

test_that("import keeps the annotated screen separate from model covariates", {
    sce <- annotated_screen()
    original <- annotated_screen()
    fit <- import_data_from_sce(sce, "low", extra_covariates = "batch")
    expect_true(methods::validObject(fit))
    expect_identical(sce, original)

    # The original library sizes are deliberately wrong. The model should
    # see fresh QC metrics and only the selected extra column.
    covariates <- get_cell_covariates(fit)
    expect_equal(covariates$response_n_umis, c(4, 2, 8, 4, 7, 9))
    expect_equal(covariates$response_p_mito, 1:6 / covariates$response_n_umis)
    expect_identical(covariates$batch, sce$batch)
    expect_false("donor" %in% names(covariates))
    fit <- set_analysis_parameters(fit, formula_object = ~batch)
    expect_identical(colnames(fit@covariate_matrix), c("(Intercept)", "batchy"))
    expect_identical(
        SummarizedExperiment::colData(fit@data),
        SummarizedExperiment::colData(sce)
    )
    expect_identical(
        SummarizedExperiment::rowData(fit@data),
        SummarizedExperiment::rowData(sce)
    )
    expect_identical(S4Vectors::metadata(fit@data), S4Vectors::metadata(sce))
    expect_identical(
        SingleCellExperiment::reducedDims(fit@data),
        SingleCellExperiment::reducedDims(sce)
    )
    expect_identical(
        SingleCellExperiment::altExp(fit@data, "protein"),
        SingleCellExperiment::altExp(sce, "protein")
    )
    expect_identical(
        SummarizedExperiment::assay(fit@data, "logcounts"),
        SummarizedExperiment::assay(sce, "logcounts")
    )
    expect_equal(
        as.matrix(get_response_matrix(fit)),
        SummarizedExperiment::assay(sce, "counts")
    )
    guides <- SingleCellExperiment::altExp(sce, "grna")
    expect_equal(
        as.matrix(get_grna_matrix(fit)),
        SummarizedExperiment::assay(guides, "counts")
    )
    expect_false(
        "batch" %in%
            names(get_cell_covariates(import_data_from_sce(sce, "low")))
    )
    expect_error(
        import_data_from_sce(sce, "low", "unknown"),
        "extra_covariates"
    )
    expect_error(
        import_data_from_sce(sce, "low", c("batch", "batch")),
        "extra_covariates"
    )
})

test_that("vector import preserves guide annotations and uses target coordinates for cis pairs", {
    sce <- annotated_screen()
    guides <- SingleCellExperiment::altExp(sce, "grna")
    SummarizedExperiment::rowData(guides)$vector_id <- c("v", "v", "nt")
    SummarizedExperiment::rowData(guides)$target_chr <- c("chr1", "chr1", NA)
    SummarizedExperiment::rowData(guides)$target_start <- c(10, 40, NA)
    SummarizedExperiment::rowData(guides)$target_end <- c(20, 50, NA)
    SingleCellExperiment::altExp(sce, "grna") <- guides
    fit <- import_data_from_sce(sce, "low")
    expect_true(methods::validObject(fit))
    expect_identical(rownames(get_grna_matrix(fit)), c("v", "nt"))
    expect_equal(as.numeric(get_grna_matrix(fit)["v", ]), c(5, 0, 5, 0, 1, 5))
    expect_equal(get_cell_covariates(fit)$grna_n_nonzero, c(1, 1, 1, 1, 2, 1))
    pairs <- construct_cis_pairs(
        fit,
        distance_threshold = 0L,
        response_position_data_frame = data.frame(
            response_id = c("r1", "r2"),
            chr = "chr1",
            position = c(30, 50)
        )
    )
    expect_identical(pairs$response_id, "r1")
    fit <- set_analysis_parameters(
        fit,
        formula_object = ~1,
        discovery_pairs = pairs
    )
    fit <- assign_grnas(fit, method = "thresholding", threshold = 5)
    expect_equal(which(as.matrix(get_grna_assignments(fit))["v", ]), c(1, 3, 6))
    stored <- SingleCellExperiment::altExp(fit@data, "grna")
    expect_identical(
        SummarizedExperiment::rowData(stored),
        SummarizedExperiment::rowData(guides)
    )
    expect_identical(S4Vectors::metadata(stored), S4Vectors::metadata(guides))
    expect_identical(
        SummarizedExperiment::assay(stored, "detected"),
        SummarizedExperiment::assay(guides, "detected")
    )
    expect_equal(
        as.matrix(SummarizedExperiment::assay(stored, "counts")),
        SummarizedExperiment::assay(guides, "counts")
    )
})

test_that("cell IDs come from the screen, stored barcodes or column order", {
    check_ids <- function(sce, ids) {
        fit <- import_data_from_sce(sce, "high", "batch")
        expect_identical(colnames(get_response_matrix(fit)), ids)
        expect_identical(colnames(get_grna_matrix(fit)), ids)
        expect_identical(rownames(get_cell_covariates(fit)), ids)
    }
    sce <- annotated_screen()
    colnames(sce) <- as.character(6:1)
    check_ids(sce, as.character(6:1))
    colnames(sce) <- rev(paste0("bc", 1:6))
    expect_error(import_data_from_sce(sce, "high"), "different orders")
    colnames(sce) <- NULL
    check_ids(sce, paste0("bc", 1:6))
    sce <- annotated_screen(NULL)
    check_ids(sce, paste0("cell_", 1:6))
    guides <- SingleCellExperiment::altExp(sce, "grna")
    counts <- SummarizedExperiment::assay(guides, "counts")
    colnames(counts) <- letters[1:6]
    SummarizedExperiment::assay(
        guides,
        "counts",
        withDimnames = FALSE
    ) <- counts
    SingleCellExperiment::altExp(sce, "grna") <- guides
    check_ids(sce, letters[1:6])
})

test_that("shared screen labels cannot hide mismatched assays", {
    sce <- annotated_screen()
    guides <- SingleCellExperiment::altExp(sce, "grna")
    counts <- SummarizedExperiment::assay(guides, "counts")
    for (ids in list(rev(colnames(sce)), letters[1:6])) {
        colnames(counts) <- ids
        SummarizedExperiment::assay(
            guides,
            "counts",
            withDimnames = FALSE
        ) <- counts
        SingleCellExperiment::altExp(sce, "grna") <- guides
        expect_error(import_data_from_sce(sce, "low"), "same order")
    }
    expect_error(
        import_data_from_sce(annotated_screen(rep("x", 6)), "low"),
        "unique"
    )
})

test_that("guide targets are required and target locations must be unambiguous", {
    sce <- annotated_screen()
    guides <- SingleCellExperiment::altExp(sce, "grna")
    import <- function(data) {
        SummarizedExperiment::rowData(guides) <- data
        SingleCellExperiment::altExp(sce, "grna") <- guides
        import_data_from_sce(sce, "low")
    }
    data <- SummarizedExperiment::rowData(guides)
    for (missing in list(NULL, c("A", "A", ""), c("A", NA, "B"))) {
        invalid <- data
        invalid$grna_target <- missing
        expect_error(import(invalid), "grna_target")
    }
    data$chr <- "chr1"
    expect_error(import(data), "together")
    data$start <- c(1, 3, NA)
    data$end <- c(2, 4, 6)
    expect_error(import(data), "all three")
    data$start <- c(1, 3, 5)
    expect_equal(import(data)@grna_target_data_frame$start, data$start)
    conflicting <- data
    conflicting$chr[1L] <- "chr2"
    expect_error(import(conflicting), "one chromosome")
    data$target_chr <- "chr1"
    expect_error(import(data), "one set")
})

test_that("import checks the screen structure before running an analysis", {
    expect_error(import_data_from_sce(list(), "low"), "SingleCellExperiment")
    sce <- annotated_screen()
    SingleCellExperiment::altExpNames(sce) <- c("grna", "vector")
    expect_error(import_data_from_sce(sce, "low"), "Rename")
    SingleCellExperiment::altExpNames(sce) <- c("guides", "protein")
    expect_error(import_data_from_sce(sce, "low"), "grna")
    sce <- annotated_screen()
    rownames(sce) <- c("r1", " ")
    expect_error(import_data_from_sce(sce, "low"), "nonblank ID")
    SummarizedExperiment::assayNames(sce) <- c("raw", "logcounts")
    expect_error(import_data_from_sce(sce, "low"), "counts")
})

test_that("annotated and matrix imports give the same model and assignments", {
    data(lowmoi_example_data)
    input <- lowmoi_example_data
    targets <- input$grna_target_data_frame
    index <- match(rownames(input$grna_matrix), targets$grna_id)
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = input$grna_matrix),
        rowData = S4Vectors::DataFrame(grna_target = targets$grna_target[index])
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = input$response_matrix),
        colData = input$extra_covariates,
        altExps = list(grna = guides)
    )
    sce$unused <- rep(NA, ncol(sce))
    actual <- import_data_from_sce(sce, "low", "batch")
    expected <- import_data(
        input$response_matrix,
        input$grna_matrix,
        targets,
        "low",
        input$extra_covariates
    )
    expect_identical(get_response_matrix(actual), get_response_matrix(expected))
    expect_identical(get_grna_matrix(actual), get_grna_matrix(expected))
    expect_identical(get_cell_covariates(actual), get_cell_covariates(expected))
    expect_identical(
        names(SummarizedExperiment::colData(expected@data)),
        "batch"
    )
    expect_identical(
        SingleCellExperiment::int_colData(actual@data)[["sceptre"]],
        SingleCellExperiment::int_colData(expected@data)[["sceptre"]]
    )
    analyze <- function(object) {
        fit <- set_analysis_parameters(object)
        fit <- assign_grnas(fit, method = "maximum")
        list(
            design = fit@covariate_matrix,
            assignments = get_grna_assignments(fit)
        )
    }
    expect_equal(analyze(actual), analyze(expected))
})

test_that("selected annotations follow cell order and are stored only once", {
    sce <- annotated_screen()
    fit <- import_data_from_sce(sce, "low", c("donor", "batch"))
    metrics <- SingleCellExperiment::int_colData(fit@data)[["sceptre"]]
    expect_identical(
        names(metrics),
        c(
            "response_n_nonzero",
            "response_n_umis",
            "response_p_mito",
            "grna_n_nonzero",
            "grna_n_umis"
        )
    )
    expected <- get_cell_covariates(fit)
    expect_identical(names(expected), c(names(metrics), "donor", "batch"))

    # The getter must read the selected columns from the screen, even
    # after cells have been reordered and an annotation has changed.
    keep <- c(4L, 1L, 3L)
    fit@data <- fit@data[, keep]
    fit@data$batch <- c("x", "y", "z")
    expected <- expected[keep, ]
    expected$batch <- fit@data$batch
    expect_identical(get_cell_covariates(fit), expected)
})

test_that("updateObject separates covariates on earlier SCE-backed screens", {
    fit <- import_data_from_sce(annotated_screen(), "low", "batch")
    expected <- get_cell_covariates(fit)
    combined <- S4Vectors::DataFrame(expected)

    # Earlier annotated imports stored a copy of batch with the metrics.
    old <- fit
    SingleCellExperiment::int_colData(old@data)$sceptre <- combined
    expect_error(get_cell_covariates(old), "updateObject")
    updated <- sceptre::updateObject(old)
    expect_identical(get_cell_covariates(updated), expected)
    expect_identical(
        SummarizedExperiment::colData(updated@data),
        SummarizedExperiment::colData(fit@data)
    )

    # Earlier matrix imports stored everything in colData.
    SingleCellExperiment::int_colData(old@data)$sceptre <- NULL
    SummarizedExperiment::colData(old@data) <- combined
    updated <- sceptre::updateObject(old)
    expect_identical(
        names(SummarizedExperiment::colData(updated@data)),
        "batch"
    )
    expect_identical(get_cell_covariates(updated), expected)
    expect_identical(sceptre::updateObject(updated), updated)
})
