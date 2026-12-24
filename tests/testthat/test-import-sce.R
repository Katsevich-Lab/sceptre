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
            donor = rep(1:3, each = 2)
        ),
        altExps = list(grna = guides, protein = guides),
        reducedDims = list(PCA = matrix(1:12, ncol = 2)),
        metadata = list(study = "test")
    )
}

test_that("import preserves the screen and uses all cell annotations as extra covariates", {
    sce <- annotated_screen()
    original <- annotated_screen()
    sceptre_object <- import_data_from_sce(sce, "low")
    expect_true(methods::validObject(sceptre_object))
    expect_identical(sce, original)

    # Both annotations are available even when the formula uses only batch.
    covariates <- get_cell_covariates(sceptre_object)
    expect_equal(covariates$response_n_umis, c(4, 2, 8, 4, 7, 9))
    expect_equal(covariates$response_p_mito, 1:6 / covariates$response_n_umis)
    expect_identical(covariates$batch, sce$batch)
    expect_identical(covariates$donor, sce$donor)
    sceptre_object <- set_analysis_parameters(
        sceptre_object,
        formula_object = ~batch
    )
    expect_identical(
        colnames(sceptre_object@covariate_matrix),
        c("(Intercept)", "batchy")
    )
    expect_identical(
        SummarizedExperiment::colData(sceptre_object@data),
        SummarizedExperiment::colData(sce)
    )
    expect_identical(
        SummarizedExperiment::rowData(sceptre_object@data),
        SummarizedExperiment::rowData(sce)
    )
    expect_identical(
        S4Vectors::metadata(sceptre_object@data),
        S4Vectors::metadata(sce)
    )
    expect_identical(
        SingleCellExperiment::reducedDims(sceptre_object@data),
        SingleCellExperiment::reducedDims(sce)
    )
    expect_identical(
        SingleCellExperiment::altExp(sceptre_object@data, "protein"),
        SingleCellExperiment::altExp(sce, "protein")
    )
    expect_identical(
        SummarizedExperiment::assay(sceptre_object@data, "logcounts"),
        SummarizedExperiment::assay(sce, "logcounts")
    )
    expect_equal(
        as.matrix(get_response_matrix(sceptre_object)),
        SummarizedExperiment::assay(sce, "counts")
    )
    guides <- SingleCellExperiment::altExp(sce, "grna")
    expect_equal(
        as.matrix(get_grna_matrix(sceptre_object)),
        SummarizedExperiment::assay(guides, "counts")
    )
})

test_that("import checks all cell covariates before fitting a model", {
    sce <- annotated_screen()
    names(SummarizedExperiment::colData(sce)) <- c("batch", "batch")
    expect_error(import_data_from_sce(sce, "low"), "unique name")

    sce <- annotated_screen()
    sce$response_n_umis <- seq_len(ncol(sce))
    expect_error(import_data_from_sce(sce, "low"), "reserved")

    sce <- annotated_screen()
    sce$donor[1L] <- NA
    expect_error(import_data_from_sce(sce, "low"), "NA values")
})

test_that("vector import preserves guide annotations and uses target coordinates for cis pairs", {
    sce <- annotated_screen()
    guides <- SingleCellExperiment::altExp(sce, "grna")
    SummarizedExperiment::rowData(guides)$vector_id <- c("v", "v", "nt")
    SummarizedExperiment::rowData(guides)$target_chr <- c("chr1", "chr1", NA)
    SummarizedExperiment::rowData(guides)$target_start <- c(10, 40, NA)
    SummarizedExperiment::rowData(guides)$target_end <- c(20, 50, NA)
    SingleCellExperiment::altExp(sce, "grna") <- guides
    sceptre_object <- import_data_from_sce(sce, "low")
    expect_true(methods::validObject(sceptre_object))
    expect_identical(rownames(get_grna_matrix(sceptre_object)), c("v", "nt"))
    expect_equal(
        as.numeric(get_grna_matrix(sceptre_object)["v", ]),
        c(5, 0, 5, 0, 1, 5)
    )
    expect_equal(
        get_cell_covariates(sceptre_object)$grna_n_nonzero,
        c(1, 1, 1, 1, 2, 1)
    )
    pairs <- construct_cis_pairs(
        sceptre_object,
        distance_threshold = 0L,
        response_position_data_frame = data.frame(
            response_id = c("r1", "r2"),
            chr = "chr1",
            position = c(30, 50)
        )
    )
    expect_identical(pairs$response_id, "r1")
    sceptre_object <- set_analysis_parameters(
        sceptre_object,
        formula_object = ~1,
        discovery_pairs = pairs
    )
    sceptre_object <- assign_grnas(
        sceptre_object,
        method = "thresholding",
        threshold = 5
    )
    expect_equal(
        which(as.matrix(get_grna_assignments(sceptre_object))["v", ]),
        c(1, 3, 6)
    )
    stored <- SingleCellExperiment::altExp(sceptre_object@data, "grna")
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
        sceptre_object <- import_data_from_sce(sce, "high")
        expect_identical(colnames(get_response_matrix(sceptre_object)), ids)
        expect_identical(colnames(get_grna_matrix(sceptre_object)), ids)
        expect_identical(rownames(get_cell_covariates(sceptre_object)), ids)
    }
    sce <- annotated_screen()
    colnames(sce) <- as.character(6:1)
    check_ids(sce, as.character(6:1))
    colnames(sce) <- rev(paste0("bc", 1:6))
    expect_error(import_data_from_sce(sce, "high"), "same order")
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

test_that("adding an assay after renaming cells preserves the original alignment", {
    sce <- annotated_screen()
    colnames(sce) <- letters[1:6]
    SummarizedExperiment::assay(sce, "normalized") <-
        log1p(SummarizedExperiment::assay(sce, "counts"))
    guides <- SingleCellExperiment::altExp(sce, "grna")
    expected <- SummarizedExperiment::assay(guides, "counts")
    check_counts <- function(screen) {
        sceptre_object <- import_data_from_sce(screen, "low")
        expect_equal(as.matrix(get_grna_matrix(sceptre_object)), expected)
    }
    check_counts(sce)

    # Editing guide annotations updates the experiment's cell names but
    # can leave the original barcodes on its stored counts.
    SummarizedExperiment::rowData(guides)$score <- 1:3
    SingleCellExperiment::altExp(sce, "grna") <- guides
    check_counts(sce)
})

test_that("stored feature IDs cannot silently swap guides or responses", {
    sce <- annotated_screen()
    reverse_rows <- function(experiment) {
        counts <- SummarizedExperiment::assay(experiment, "counts")
        SummarizedExperiment::assay(
            experiment,
            "counts",
            withDimnames = FALSE
        ) <- counts[rev(seq_len(nrow(counts))), ]
        experiment
    }
    expect_error(import_data_from_sce(reverse_rows(sce), "low"), "row IDs")
    guides <- SingleCellExperiment::altExp(sce, "grna")
    SingleCellExperiment::altExp(sce, "grna") <- reverse_rows(guides)
    expect_error(import_data_from_sce(sce, "low"), "row IDs")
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

test_that("partial barcode overlap cannot hide a cell swap", {
    sce <- annotated_screen(NULL)
    colnames(sce) <- paste0("c", 1:6)
    guides <- SingleCellExperiment::altExp(sce, "grna")
    counts <- SummarizedExperiment::assay(guides, "counts")[, c(2, 1, 3:6)]
    colnames(counts)[6] <- "other"
    SummarizedExperiment::assay(
        guides,
        "counts",
        withDimnames = FALSE
    ) <- counts
    SingleCellExperiment::altExp(sce, "grna") <- guides
    expect_error(import_data_from_sce(sce, "low"), "same order")
})

test_that("import rejects conflicting copies of annotations it reads", {
    for (field in c("grna_target", "vector_id", "target_chr")) {
        sce <- annotated_screen()
        guides <- SingleCellExperiment::altExp(sce, "grna")
        annotations <- SummarizedExperiment::rowData(guides)
        annotations$target_start <- 1:3
        annotations$target_end <- 4:6
        annotations$target_chr <- rep("chr1", 3)
        annotations[[field]] <- c("A", "A", "control")
        annotations$other <- c("B", "B", "control")
        names(annotations)[ncol(annotations)] <- field
        SummarizedExperiment::rowData(guides) <- annotations
        SingleCellExperiment::altExp(sce, "grna") <- guides
        expect_error(import_data_from_sce(sce, "low"), field)
    }
    sce <- annotated_screen()
    SummarizedExperiment::rowData(sce)$other <- c("A", "MT-B")
    names(SummarizedExperiment::rowData(sce)) <- c("gene_name", "gene_name")
    expect_error(import_data_from_sce(sce, "low"), "gene_name")
})

test_that("import checks target positions before constructing cis pairs", {
    sce <- annotated_screen()
    guides <- SingleCellExperiment::altExp(sce, "grna")
    data <- SummarizedExperiment::rowData(guides)
    data$target_chr <- c("chr1", "chr1", NA)
    data$target_end <- c(99, 150, NA)
    import <- function(start) {
        data$target_start <- start
        SummarizedExperiment::rowData(guides) <- data
        SingleCellExperiment::altExp(sce, "grna") <- guides
        import_data_from_sce(sce, "low")
    }
    # Text would put "101" before "90" when finding the leftmost position.
    expect_error(import(c("90", "101", NA)), "numeric")
    expect_error(import(c(100, 101, NA)), "end")
    expect_error(import(c(0, 101, NA)), "positive")
    expect_error(import(c(90.5, 101, NA)), "whole numbers")
    expect_equal(
        import(S4Vectors::Rle(c(90, 101, NA)))@grna_target_data_frame$start,
        c(90, 101, NA)
    )
})

test_that("guide targets are required and coordinates must be complete when supplied", {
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
    invalid <- data
    invalid$grna_target <- list("A", c("A", "B"), "non-targeting")
    expect_error(import(invalid), "one `grna_target`")
    data$chr <- "chr1"
    expect_error(import(data), "together")
    data$start <- c(1, 3, NA)
    data$end <- c(2, 4, 6)
    expect_error(import(data), "all three")
    data$start <- c(1, 3, 5)
    incomplete <- data
    incomplete$vector_id <- c("v", "v", "nt")
    incomplete[1L, c("chr", "start", "end")] <- NA
    expect_error(import(incomplete), "all guides on a vector")
    expect_equal(import(data)@grna_target_data_frame$start, data$start)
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
    # The default formula includes batch but omits a donor with 20 levels.
    # Both columns must still be available from get_cell_covariates().
    input$extra_covariates$donor <- factor(
        seq_len(ncol(input$response_matrix)) %% 20L
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = input$response_matrix),
        colData = input$extra_covariates,
        altExps = list(grna = guides)
    )
    actual <- import_data_from_sce(sce, "low")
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
        c("batch", "donor")
    )
    expect_identical(
        SingleCellExperiment::int_colData(actual@data)$sceptre,
        SingleCellExperiment::int_colData(expected@data)$sceptre
    )
    analyze <- function(sceptre_object) {
        sceptre_object <- set_analysis_parameters(sceptre_object)
        sceptre_object <- assign_grnas(sceptre_object, method = "maximum")
        list(
            design = sceptre_object@covariate_matrix,
            assignments = get_grna_assignments(sceptre_object)
        )
    }
    result <- analyze(actual)
    expect_equal(result, analyze(expected))
    expect_true(any(startsWith(colnames(result$design), "batch")))
    expect_false(any(startsWith(colnames(result$design), "donor")))
})

test_that("cell annotations and QC metrics follow the same cell order", {
    sce <- annotated_screen()
    sceptre_object <- import_data_from_sce(sce, "low")
    metrics <- SingleCellExperiment::int_colData(sceptre_object@data)$sceptre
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
    expected <- get_cell_covariates(sceptre_object)
    expect_identical(names(expected), c(names(metrics), "batch", "donor"))

    # Reordering the cells and editing batch should both be visible in the getter.
    keep <- c(4L, 1L, 3L)
    sceptre_object@data <- sceptre_object@data[, keep]
    sceptre_object@data$batch <- c("x", "y", "z")
    expected <- expected[keep, ]
    expected$batch <- sceptre_object@data$batch
    expect_identical(get_cell_covariates(sceptre_object), expected)
})
