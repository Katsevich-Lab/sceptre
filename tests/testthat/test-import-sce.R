# Two guides target A. The third is a non-targeting control.
annotated_screen <- function(ids = paste0("bc", 1:6), guide_data = NULL) {
    response <- rbind(r1 = 1:6, r2 = c(3, 0, 5, 0, 2, 3))
    counts <- rbind(
        g1 = c(3, 0, 1, 0, 1, 3),
        g2 = c(2, 0, 4, 0, 0, 2),
        nt = c(0, 5, 0, 6, 8, 0)
    )
    protein <- rbind(CD4 = c(6, 1, 3, 8, 7, 2))
    colnames(response) <- colnames(counts) <- colnames(protein) <- ids
    if (is.null(guide_data)) {
        guide_data <- S4Vectors::DataFrame(
            grna_target = c("A", "A", "non-targeting"),
            spacer = c("AC", "TT", "CG")
        )
    }
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = counts, detected = counts > 0),
        rowData = guide_data,
        metadata = list(library = "test")
    )
    proteins <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = protein)
    )
    cells <- S4Vectors::DataFrame(batch = rep(c("x", "y"), 3))
    S4Vectors::metadata(cells) <- list(source = "sample sheet")
    SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response, logcounts = log1p(response)),
        rowData = S4Vectors::DataFrame(gene_name = c("MT-A", "B")),
        colData = cells,
        altExps = list(grna = guides, protein = proteins),
        reducedDims = list(PCA = matrix(1:12, ncol = 2)),
        metadata = list(study = "test")
    )
}

test_that("import preserves the annotated screen and leaves the input unchanged", {
    sce <- annotated_screen()
    sceptre_object <- import_data_from_sce(sce, "low")
    screen <- sceptre_object@data
    expect_true(methods::validObject(sceptre_object))
    expect_identical(sce, annotated_screen())
    expect_identical(
        SummarizedExperiment::colData(screen)["batch"],
        SummarizedExperiment::colData(sce)
    )
    expect_identical(
        SummarizedExperiment::rowData(screen),
        SummarizedExperiment::rowData(sce)
    )
    expect_identical(S4Vectors::metadata(screen), S4Vectors::metadata(sce))
    expect_identical(
        SingleCellExperiment::reducedDims(screen),
        SingleCellExperiment::reducedDims(sce)
    )
    expect_identical(
        SummarizedExperiment::assay(screen, "logcounts"),
        SummarizedExperiment::assay(sce, "logcounts")
    )

    # Only the gene symbol MT-A tells us that row r1 is mitochondrial.
    covariates <- get_cell_covariates(sceptre_object)
    expect_equal(covariates$response_p_mito, 1:6 / covariates$response_n_umis)
    keep <- c(4L, 1L, 3L)
    sceptre_object@data <- screen[, keep]
    expect_identical(get_cell_covariates(sceptre_object), covariates[keep, ])
    expect_identical(
        SingleCellExperiment::altExp(sceptre_object@data, "protein"),
        SingleCellExperiment::altExp(sce, "protein")[, keep]
    )
})

test_that("vector import keeps guide annotations and uses target positions for cis pairs", {
    sce <- annotated_screen(
        guide_data = S4Vectors::DataFrame(
            grna_target = c("A", "A", "non-targeting"),
            vector_id = c("v", "v", "nt"),
            target_chr = c("chr1", "chr1", NA),
            target_start = S4Vectors::Rle(c(10, 40, NA)),
            target_end = c(20, 50, NA)
        )
    )
    sceptre_object <- import_data_from_sce(sce, "low")
    vectors <- get_grna_matrix(sceptre_object)
    expect_equal(as.numeric(vectors["v", ]), c(5, 0, 5, 0, 1, 5))

    # Convert the sparse counts back to a matrix so we can compare the
    # entire guide experiment, including its other assay and annotations.
    original <- SingleCellExperiment::altExp(sce, "grna")
    stored <- SingleCellExperiment::altExp(sceptre_object@data, "grna")
    SummarizedExperiment::assay(stored, "counts") <- as.matrix(
        SummarizedExperiment::assay(stored, "counts")
    )
    expect_identical(stored, original)

    # The two target intervals span 10 to 50. At distance zero only
    # the response at their combined midpoint (30) should match.
    positions <- data.frame(
        response_id = c("r1", "r2"),
        chr = "chr1",
        position = c(30, 50)
    )
    pairs <- construct_cis_pairs(
        sceptre_object,
        distance_threshold = 0L,
        response_position_data_frame = positions
    )
    expect_identical(pairs$response_id, "r1")
})

test_that("import uses stored barcodes or generates IDs in column order", {
    sce <- annotated_screen()
    colnames(sce) <- NULL
    expect_identical(
        colnames(import_data_from_sce(sce, "low")@data),
        paste0("bc", 1:6)
    )
    sce <- annotated_screen(NULL)
    expect_identical(
        colnames(import_data_from_sce(sce, "low")@data),
        paste0("cell_", 1:6)
    )

    # Only the protein experiment has barcodes.
    protein <- SingleCellExperiment::altExp(sce, "protein")
    colnames(protein) <- letters[1:6]
    SingleCellExperiment::altExp(
        sce,
        "protein",
        withDimnames = FALSE
    ) <- protein
    expect_identical(
        colnames(import_data_from_sce(sce, "low")@data),
        letters[1:6]
    )
})

test_that("import preserves the original labels on other assays after a rename", {
    sce <- annotated_screen()
    colnames(sce) <- letters[1:6]
    other_assays <- function(sce) {
        guides <- SingleCellExperiment::altExp(
            sce,
            "grna",
            withDimnames = FALSE
        )
        list(
            SummarizedExperiment::assays(sce, withDimnames = FALSE)$logcounts,
            SummarizedExperiment::assays(guides, withDimnames = FALSE)$detected
        )
    }
    screen <- import_data_from_sce(sce, "low")@data
    expect_identical(other_assays(screen), other_assays(sce))
})

test_that("renaming cells before editing the screen preserves alignment", {
    sce <- annotated_screen()
    colnames(sce) <- letters[1:6]
    counts <- SummarizedExperiment::assay(sce, "counts")
    SummarizedExperiment::assay(sce, "normalized") <- log1p(counts)
    guides <- SingleCellExperiment::altExp(sce, "grna")
    expected <- SummarizedExperiment::assay(guides, "counts")
    check_counts <- function(sce) {
        sceptre_object <- import_data_from_sce(sce, "low")
        expect_equal(as.matrix(get_grna_matrix(sceptre_object)), expected)
    }
    check_counts(sce)
    SummarizedExperiment::rowData(guides)$score <- 1:3
    SingleCellExperiment::altExp(sce, "grna") <- guides
    check_counts(sce)
})

test_that("shared labels cannot hide swapped features or cells", {
    # Replace the stored counts without changing the experiment's labels.
    replace_counts <- function(experiment, counts) {
        SummarizedExperiment::assay(
            experiment,
            "counts",
            withDimnames = FALSE
        ) <- counts
        experiment
    }
    sce <- annotated_screen()
    response <- SummarizedExperiment::assay(sce, "counts")
    reversed <- replace_counts(sce, response[2:1, ])
    expect_error(import_data_from_sce(reversed, "low"), "row IDs")

    guides <- SingleCellExperiment::altExp(sce, "grna")
    counts <- SummarizedExperiment::assay(guides, "counts")
    SingleCellExperiment::altExp(sce, "grna") <- replace_counts(
        guides,
        counts[3:1, ]
    )
    expect_error(import_data_from_sce(sce, "low"), "row IDs")
    for (name in c("grna", "protein")) {
        sce <- annotated_screen()
        experiment <- SingleCellExperiment::altExp(sce, name)
        counts <- SummarizedExperiment::assay(experiment, "counts")
        SingleCellExperiment::altExp(sce, name) <- replace_counts(
            experiment,
            counts[, 6:1, drop = FALSE]
        )
        expect_error(import_data_from_sce(sce, "low"), "same order")
        expect_error(write_screen(sce, tempfile()), "same order")
    }

    sce <- annotated_screen()
    pca <- SingleCellExperiment::reducedDim(sce, "PCA")[6:1, ]
    SingleCellExperiment::reducedDim(sce, "PCA", withDimnames = FALSE) <- pca
    expect_error(import_data_from_sce(sce, "low"), "same order")

    # Swapping bc1 and bc2 must still fail if another cell was renamed.
    sce <- annotated_screen()
    colnames(sce) <- c("bc2", "bc1", "bc3", "bc4", "bc5", "other")
    expect_error(import_data_from_sce(sce, "low"), "same order")
})

test_that("import checks the screen structure and all cell annotations", {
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

    sce <- annotated_screen()
    sce$donor <- 1:6
    for (name in c("batch", "", NA_character_)) {
        names(SummarizedExperiment::colData(sce)) <- c("batch", name)
        expect_error(import_data_from_sce(sce, "low"), "unique name")
    }
    sce <- annotated_screen()
    sce$batch[1L] <- NA
    expect_error(import_data_from_sce(sce, "low"), "NA values")

    sce <- annotated_screen()
    sce$scores <- matrix(1:12, ncol = 2)
    expect_error(import_data_from_sce(sce, "low"), "scores")
    sce$scores <- S4Vectors::DataFrame(left = 1:6, right = 6:1)
    expect_error(import_data_from_sce(sce, "low"), "scores")
})

import_guides <- function(data) {
    import_data_from_sce(annotated_screen(guide_data = data), "low")
}

test_that("each annotation used by sceptre has a unique name and one value per row", {
    data <- S4Vectors::DataFrame(grna_target = c("A", "A", "non-targeting"))
    data$other <- c("B", "B", "non-targeting")
    for (field in c("grna_target", "vector_id")) {
        duplicate <- data
        duplicate[[field]] <- data$grna_target
        names(duplicate)[2L] <- field
        expect_error(import_guides(duplicate), field)
    }
    data$grna_target <- c("A", NA, "B")
    expect_error(import_guides(data), "grna_target")
    data$grna_target <- list("A", c("A", "B"), "non-targeting")
    expect_error(import_guides(data), "one `grna_target`")
})

test_that("target coordinates use one convention and complete numeric intervals", {
    data <- S4Vectors::DataFrame(
        grna_target = c("A", "A", "non-targeting"),
        chr = "chr1"
    )
    expect_error(import_guides(data), "together")
    data$end <- c(99, 150, 6)
    data$start <- c(90, 101, NA)
    expect_error(import_guides(data), "all three")
    # Text would put "101" before "90" when finding the leftmost position.
    data$start <- c("90", "101", "5")
    expect_error(import_guides(data), "numeric")
    data$start <- c(100, 101, 5)
    expect_error(import_guides(data), "end")
    data$start <- c(0, 101, 5)
    expect_error(import_guides(data), "positive")
    data$start <- c(90.5, 101, 5)
    expect_error(import_guides(data), "whole numbers")
    data$start <- c(90, 101, 5)
    expect_equal(import_guides(data)@grna_target_data_frame$start, data$start)
    data$target_chr <- "chr1"
    expect_error(import_guides(data), "one set")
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
