test_that("an SCE import uses the same counts and covariates as a matrix import", {
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    batch_data <- inputs$extra_covariates
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = inputs$response_matrix),
        colData = S4Vectors::DataFrame(batch_data)
    )
    target_info <- inputs$grna_target_data_frame
    guide_counts <- inputs$grna_matrix
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = guide_counts),
        rowData = S4Vectors::DataFrame(
            grna_target = target_info$grna_target[
                match(rownames(guide_counts), target_info$grna_id)
            ]
        )
    )
    SingleCellExperiment::altExp(sce, "CRISPR Guide Capture") <- guides
    actual <- import_data_from_sce(
        sce, moi = "low", grna_altexp = "CRISPR Guide Capture",
        extra_covariates = names(batch_data)
    )
    expected <- import_data(
        inputs$response_matrix, guide_counts, target_info,
        moi = "low", extra_covariates = batch_data
    )

    expect_true(methods::is(actual@data, "SingleCellExperiment"))
    expect_identical(SingleCellExperiment::altExpNames(actual@data), "grna")
    expect_identical(get_response_matrix(actual), get_response_matrix(expected))
    expect_identical(get_grna_matrix(actual), get_grna_matrix(expected))
    expect_identical(get_cell_covariates(actual), get_cell_covariates(expected))
    expect_identical(
        sort(actual@grna_target_data_frame$grna_id),
        sort(expected@grna_target_data_frame$grna_id)
    )
})

test_that("SCE import uses current cell names and preserves column order", {
    response <- matrix(
        c(1, 2, 3, 4, 5, 6), nrow = 2,
        dimnames = list(c("gene1", "gene2"), c("A", "B", "C"))
    )
    guide <- matrix(
        c(3, 0, 0, 2, 1, 0), nrow = 2,
        dimnames = list(c("g1", "g2"), colnames(response))
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response),
        colData = S4Vectors::DataFrame(batch = c("one", "two", "two"))
    )
    SingleCellExperiment::altExp(sce, "grna") <-
        SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = guide),
            rowData = S4Vectors::DataFrame(grna_target = c("gene1", "non-targeting"))
        )

    import <- function(x) import_data_from_sce(x, moi = "low", extra_covariates = "batch")
    check_cells <- function(x, ids) {
        object <- import(x)
        expect_identical(colnames(get_response_matrix(object)), ids)
        expect_identical(colnames(get_grna_matrix(object)), ids)
        expect_identical(rownames(get_cell_covariates(object)), ids)
        expect_equal(unname(as.matrix(get_response_matrix(object))), unname(response))
        expect_equal(unname(as.matrix(get_grna_matrix(object))), unname(guide))
        expect_identical(get_cell_covariates(object)$batch, c("one", "two", "two"))
    }

    # Keep the stored assay labels unchanged when renaming the experiment.
    colnames(sce) <- c("X", "Y", "Z")
    check_cells(sce, colnames(sce))

    # Change the underlying assay without changing the experiment labels.
    with_barcodes <- function(x, response_ids, guide_ids) {
        counts <- response
        colnames(counts) <- response_ids
        SummarizedExperiment::assay(x, "counts", withDimnames = FALSE) <- counts
        guides <- SingleCellExperiment::altExp(x, "grna")
        counts <- guide
        colnames(counts) <- guide_ids
        SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE) <- counts
        SingleCellExperiment::altExp(x, "grna") <- guides
        x
    }
    ids <- colnames(response)
    other_ids <- paste0("guide_", ids)
    check_cells(with_barcodes(sce, ids, other_ids), colnames(sce))
    check_cells(with_barcodes(sce, NULL, ids), colnames(sce))
    check_cells(with_barcodes(sce, NULL, NULL), colnames(sce))

    reversed <- sce
    guides <- SingleCellExperiment::altExp(reversed, "grna")
    SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE) <-
        guide[, rev(seq_len(ncol(guide)))]
    SingleCellExperiment::altExp(reversed, "grna") <- guides
    expect_error(import(reversed), "different orders")

    colnames(sce) <- NULL
    check_cells(sce, ids)
    check_cells(with_barcodes(sce, ids, NULL), ids)
    guide_only <- with_barcodes(sce, NULL, ids)
    check_cells(guide_only, ids)
    no_extras <- import_data_from_sce(guide_only, moi = "low")
    expect_identical(colnames(get_response_matrix(no_extras)), ids)
    check_cells(with_barcodes(sce, NULL, NULL), c("1", "2", "3"))
    expect_error(import(with_barcodes(sce, ids, other_ids)), "Supplied cell IDs")
})

test_that("SCE import rejects missing or blank IDs in either experiment", {
    import <- function(response_ids, guide_ids) {
        sce <- SingleCellExperiment::SingleCellExperiment(
            assays = list(counts = matrix(1, 2, 3, dimnames = list(response_ids, NULL)))
        )
        SingleCellExperiment::altExp(sce, "grna") <-
            SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = matrix(1, 2, 3, dimnames = list(guide_ids, NULL))),
                rowData = S4Vectors::DataFrame(grna_target = c("A", "B"))
            )
        import_data_from_sce(sce, moi = "low")
    }

    for (ids in list(NULL, c("a", NA_character_), c("a", ""), c("a", " \t"))) {
        expect_error(import(ids, c("g1", "g2")), "response experiment must have a nonblank ID")
        expect_error(import(c("r1", "r2"), ids), "guide experiment must have a nonblank ID")
    }
})

test_that("a supplied cell axis is shared by both assays and the covariates", {
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    response <- inputs$response_matrix
    guides <- inputs$grna_matrix
    cell_ids <- rev(colnames(response))
    colnames(response) <- NULL
    for (named_input in c("guides", "covariates")) {
        covariates <- inputs$extra_covariates
        colnames(guides) <- if (named_input == "guides") cell_ids else NULL
        rownames(covariates) <- if (named_input == "covariates") cell_ids else NULL
        object <- import_data(
            response, guides, inputs$grna_target_data_frame,
            moi = "low", extra_covariates = covariates
        )
        expect_identical(colnames(get_response_matrix(object)), cell_ids)
        expect_identical(colnames(get_grna_matrix(object)), cell_ids)
        expect_identical(rownames(get_cell_covariates(object)), cell_ids)
    }
})

test_that("guide annotations do not duplicate vector tests or change Bonferroni results", {
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    guides <- inputs$grna_matrix
    targets <- inputs$grna_target_data_frame
    target <- targets$grna_target[match(rownames(guides), targets$grna_id)]
    # Pair the targeting guides on each vector and leave controls separate.
    vectors <- ifelse(target == "non-targeting", rownames(guides), paste0("v_", target))
    metadata <- S4Vectors::DataFrame(grna_target = target, vector_id = vectors)
    pairs <- data.frame(
        response_id = head(rownames(inputs$response_matrix), 8L),
        grna_target = target[1L]
    )

    analyze <- function(metadata) {
        withr::local_seed(4)
        sce <- SingleCellExperiment::SingleCellExperiment(
            assays = list(counts = inputs$response_matrix)
        )
        SingleCellExperiment::altExp(sce, "grna") <-
            SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = guides), rowData = metadata
            )
        object <- import_data_from_sce(sce, moi = "low") |>
            set_analysis_parameters(
                discovery_pairs = pairs, grna_integration_strategy = "bonferroni"
            )
        expect_identical(object@grna_target_data_frame$grna_id, unique(vectors))
        expect_equal(nrow(object@discovery_pairs), nrow(pairs))
        fit <- object |>
            assign_grnas(method = "maximum") |>
            run_qc() |>
            run_discovery_analysis(parallel = FALSE, print_progress = FALSE)
        get_result(fit, "run_discovery_analysis")
    }

    expected <- analyze(metadata)
    metadata$sequence <- paste0("guide_", seq_along(target))
    expect_equal(analyze(metadata), expected)
})
