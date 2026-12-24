test_that("a legacy 0.99.1 RDS upgrades without changing its payload", {
    # A standalone object saved by a released 0.99.1 installation.
    old <- readRDS(test_path("fixtures", "sceptre_0.99.1_lowmoi.rds"))
    expect_error(get_response_matrix(old), "updateObject", fixed = TRUE)

    # Compare the upgraded data and analysis state with the original RDS.
    updated <- sceptre::updateObject(old)
    expect_true(methods::validObject(updated))
    expect_identical(get_response_matrix(updated), attr(old, "response_matrix")[[1L]])
    expect_identical(get_grna_matrix(updated), attr(old, "grna_matrix")[[1L]])
    expect_identical(get_cell_covariates(updated), attr(old, "covariate_data_frame"))
    expect_identical(names(SummarizedExperiment::colData(updated@data)), "batch")
    metrics <- SingleCellExperiment::int_colData(updated@data)[["sceptre"]]
    expect_false("batch" %in% names(metrics))
    expect_identical(updated@grna_target_data_frame, old@grna_target_data_frame)
    expect_identical(updated@functs_called, old@functs_called)

    # After saving and reopening the upgraded object, a second upgrade
    # should leave it unchanged.
    path <- tempfile(fileext = ".rds")
    on.exit(unlink(path))
    saveRDS(updated, path)
    expect_identical(sceptre::updateObject(readRDS(path)), updated)

    # Remove every source of cell IDs to exercise sequential numbering.
    unnamed <- old
    for (slot_name in c("response_matrix", "grna_matrix")) {
        matrices <- attr(unnamed, slot_name)
        colnames(matrices[[1L]]) <- NULL
        attr(unnamed, slot_name) <- matrices
    }
    covariates <- attr(unnamed, "covariate_data_frame")
    rownames(covariates) <- NULL
    attr(unnamed, "covariate_data_frame") <- covariates
    upgraded_unnamed <- sceptre::updateObject(unnamed)
    generated_ids <- paste0("cell_", seq_len(nrow(covariates)))
    expect_identical(rownames(get_cell_covariates(upgraded_unnamed)), generated_ids)
    expect_identical(colnames(get_response_matrix(upgraded_unnamed)), generated_ids)
    expect_identical(colnames(get_grna_matrix(upgraded_unnamed)), generated_ids)

    # Storing the matrix directly breaks the legacy list layout.
    unsupported <- old
    attr(unsupported, "response_matrix") <- get_response_matrix(updated)
    expect_error(sceptre::updateObject(unsupported), "Unsupported .* storage layout")

    # Empty lists indicate that the counts live in separate ODM files.
    attr(old, "response_matrix") <- list()
    attr(old, "grna_matrix") <- list()
    expect_error(
        sceptre::updateObject(old),
        "requires both matrices in memory.*converter.*H5MU"
    )
})

test_that("upgrade requires one row per cell even with no covariate columns", {
    old <- readRDS(test_path("fixtures", "sceptre_0.99.1_lowmoi.rds"))
    response <- attr(old, "response_matrix")[[1L]]

    # Simulate a legacy QC step that stripped every covariate row.
    attr(old, "covariate_data_frame") <- data.frame()
    expect_error(sceptre::updateObject(old), "one covariate row per cell")

    # A table with no columns is valid if it retains one row per cell.
    attr(old, "covariate_data_frame") <- data.frame(row.names = colnames(response))
    updated <- sceptre::updateObject(old)
    covariates <- get_cell_covariates(updated)
    expect_identical(dim(covariates), c(ncol(response), 0L))
    expect_identical(rownames(covariates), colnames(response))
    expect_identical(updated@cells_in_use, old@cells_in_use)
})
