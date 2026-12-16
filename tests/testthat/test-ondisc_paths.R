test_that("ondisc output directories are normalized before use", {
    directory_to_write <- file.path(tempdir(), "sceptre ondisc path")
    prepared_directory <- prepare_directory_to_write(directory_to_write)

    expect_true(dir.exists(prepared_directory))
    expect_false(grepl("\\\\", prepared_directory))
    expect_false(grepl("~", prepared_directory, fixed = TRUE))
})

test_that("ondisc output paths reject tildes after normalization", {
    directory_to_write <- file.path(tempdir(), "sceptre~ondisc")
    dir.create(directory_to_write, showWarnings = FALSE)

    expect_error(
        prepare_directory_to_write(directory_to_write),
        "contains a '~' character inside a directory or file name",
        fixed = TRUE
    )
})

test_that("leading ~/ paths are accepted (expanded before the tilde check)", {
    # Use the existing home directory to test path expansion without creating
    # or deleting anything in the user's home.
    directory_to_write <- "~/"

    prepared <- prepare_directory_to_write(directory_to_write)

    expect_identical(
        prepared,
        normalizePath(path.expand("~"), winslash = "/", mustWork = TRUE)
    )
    expect_false(grepl("~", prepared, fixed = TRUE))
})

test_that("import_data can create ondisc-backed objects in a normalized directory", {
    testthat::skip_if_not_installed("ondisc")
    data("lowmoi_example_data")
    directory_to_write <- file.path(tempdir(), "sceptre ondisc import")

    sceptre_object <- import_data(
        response_matrix = lowmoi_example_data$response_matrix,
        grna_matrix = lowmoi_example_data$grna_matrix,
        grna_target_data_frame = lowmoi_example_data$grna_target_data_frame,
        extra_covariates = lowmoi_example_data$extra_covariates,
        moi = "low",
        use_ondisc = TRUE,
        directory_to_write = directory_to_write
    )

    prepared_directory <- prepare_directory_to_write(directory_to_write)
    expect_true(file.exists(file.path(prepared_directory, "response.odm")))
    expect_true(file.exists(file.path(prepared_directory, "grna.odm")))
    expect_true(methods::is(get_response_matrix(sceptre_object), "odm"))
    expect_true(methods::is(get_grna_matrix(sceptre_object), "odm"))
})

test_that("the legacy three-file archive round trips without materializing counts", {
    skip_if_not_installed("ondisc")
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    colnames(inputs$response_matrix) <- colnames(inputs$grna_matrix) <- NULL
    rownames(inputs$extra_covariates) <- NULL
    directory <- tempfile()
    dir.create(directory)
    on.exit(unlink(directory, recursive = TRUE))
    backed <- import_data(
        inputs$response_matrix, inputs$grna_matrix, inputs$grna_target_data_frame,
        moi = "low", extra_covariates = inputs$extra_covariates,
        use_ondisc = TRUE, directory_to_write = directory
    )
    write_ondisc_backed_sceptre_object(backed, directory)
    path <- file.path(directory, "sceptre_object.rds")
    saved <- readRDS(path)
    expect_identical(colnames(backed@data), as.character(seq_len(ncol(backed@data))))
    expect_identical(attr(saved, "response_matrix"), list())
    expect_identical(attr(saved, "grna_matrix"), list())
    expect_error(sceptre::updateObject(saved), "RDS and both ODM files")
    with_handles <- saved
    attr(with_handles, "response_matrix") <- list(get_response_matrix(backed))
    attr(with_handles, "grna_matrix") <- list(get_grna_matrix(backed))
    expect_error(sceptre::updateObject(with_handles), "ondisc-backed counts")
    response_file <- file.path(directory, "response.odm")
    guide_file <- file.path(directory, "grna.odm")
    reopened <- read_ondisc_backed_sceptre_object(path, response_file, guide_file)
    for (getter in list(get_response_matrix, get_grna_matrix)) {
        reopened_counts <- getter(reopened)
        original_counts <- getter(backed)
        expect_s4_class(reopened_counts, "odm")
        expect_null(colnames(reopened_counts))
        expect_identical(dimnames(reopened_counts), dimnames(original_counts))
        expect_identical(reopened_counts[1L, ], original_counts[1L, ])
    }
    expect_identical(get_cell_covariates(reopened), get_cell_covariates(backed))
    expect_true(methods::validObject(reopened))

    saved@integer_id <- bitwXor(saved@integer_id, 1L)
    saveRDS(saved, path)
    expect_error(
        read_ondisc_backed_sceptre_object(path, response_file, guide_file),
        "response_odm.*distinct IDs"
    )
})

test_that("ondisc import preserves cell IDs supplied only by the guide matrix", {
    skip_if_not_installed("ondisc")
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    colnames(inputs$response_matrix) <- NULL
    rownames(inputs$extra_covariates) <- NULL
    directory <- tempfile()
    on.exit(unlink(directory, recursive = TRUE))
    backed <- import_data(
        inputs$response_matrix, inputs$grna_matrix, inputs$grna_target_data_frame,
        moi = "low", extra_covariates = inputs$extra_covariates,
        use_ondisc = TRUE, directory_to_write = directory
    )
    expect_identical(
        rownames(get_cell_covariates(backed)),
        colnames(inputs$grna_matrix)
    )
})
