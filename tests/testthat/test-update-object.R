test_that("a legacy 0.99.1 RDS upgrades without changing its payload", {
    # A standalone object saved by a released 0.99.1 installation.
    old <- readRDS(test_path("fixtures", "sceptre_0.99.1_lowmoi.rds"))
    expect_error(get_response_matrix(old), "updateObject", fixed = TRUE)
    updated <- sceptre::updateObject(old)
    expect_true(methods::validObject(updated))
    expect_identical(get_response_matrix(updated), attr(old, "response_matrix")[[1L]])
    expect_identical(get_grna_matrix(updated), attr(old, "grna_matrix")[[1L]])
    expect_identical(get_cell_covariates(updated), attr(old, "covariate_data_frame"))
    expect_identical(updated@grna_target_data_frame, old@grna_target_data_frame)
    expect_identical(updated@functs_called, old@functs_called)

    path <- tempfile(fileext = ".rds")
    on.exit(unlink(path))
    saveRDS(updated, path)
    expect_identical(sceptre::updateObject(readRDS(path)), updated)

    unsupported <- old
    attr(unsupported, "response_matrix") <- get_response_matrix(updated)
    expect_error(sceptre::updateObject(unsupported), "Unsupported .* storage layout")
    attr(old, "response_matrix") <- list()
    attr(old, "grna_matrix") <- list()
    expect_error(sceptre::updateObject(old), "RDS and both ODM files")
})
