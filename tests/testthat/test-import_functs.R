get_cellranger_test_inputs <- function() {
    data("grna_target_data_frame_highmoi")
    directories <- paste0(
        system.file("extdata", package = "sceptre"),
        "/highmoi_example/gem_group_",
        c(1, 2)
    )
    list(
        directories = directories,
        grna_target_data_frame = grna_target_data_frame_highmoi
    )
}


copy_cellranger_input_files <- function(source_directory, output_directory) {
    dir.create(output_directory)
    input_files <- list.files(
        source_directory,
        pattern = "^(features\\.tsv|matrix\\.mtx)(\\.gz)?$",
        full.names = TRUE
    )
    file.copy(input_files, output_directory)
}


test_that("import_data_from_cellranger retains cell barcodes", {
    inputs <- get_cellranger_test_inputs()
    expected_barcodes <- unlist(
        Map(
            function(directory, batch_id) {
                barcodes <- data.table::fread(
                    file.path(directory, "barcodes.tsv.gz"),
                    header = FALSE,
                    colClasses = "character"
                )[[1L]]
                paste0("b", batch_id, "_", barcodes)
            },
            inputs$directories,
            seq_along(inputs$directories)
        ),
        use.names = FALSE
    )

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = inputs$directories,
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame
    ))

    expect_identical(
        colnames(get_response_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        colnames(get_grna_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        rownames(get_cell_covariates(sceptre_object)),
        expected_barcodes
    )
})


test_that("single-directory Cell Ranger imports retain raw cell barcodes", {
    inputs <- get_cellranger_test_inputs()
    directory <- inputs$directories[1L]
    expected_barcodes <- data.table::fread(
        file.path(directory, "barcodes.tsv.gz"),
        header = FALSE,
        colClasses = "character"
    )[[1L]]

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = directory,
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame
    ))

    expect_identical(
        colnames(get_response_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        colnames(get_grna_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        rownames(get_cell_covariates(sceptre_object)),
        expected_barcodes
    )
})


test_that("Cell Ranger barcode files remain optional", {
    inputs <- get_cellranger_test_inputs()
    directory <- file.path(tempdir(), "cellranger_without_barcodes")
    unlink(directory, recursive = TRUE)
    copy_cellranger_input_files(inputs$directories[1L], directory)

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = directory,
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame
    ))

    response <- get_response_matrix(sceptre_object)
    cell_ids <- as.character(seq_len(ncol(response)))
    expect_identical(colnames(response), cell_ids)
    expect_identical(colnames(get_grna_matrix(sceptre_object)), cell_ids)
})


test_that("Cell Ranger barcode files cannot be supplied only partially", {
    inputs <- get_cellranger_test_inputs()
    directory <- file.path(tempdir(), "cellranger_partial_barcodes")
    unlink(directory, recursive = TRUE)
    copy_cellranger_input_files(inputs$directories[1L], directory)

    expect_error(
        suppressMessages(import_data_from_cellranger(
            directories = c(directory, inputs$directories[2L]),
            moi = "high",
            grna_target_data_frame = inputs$grna_target_data_frame
        )),
        paste0(
            "Barcode files must either be present in every input directory ",
            "or absent from every input directory"
        ),
        fixed = TRUE
    )
})


test_that("batch prefixes disambiguate duplicate Cell Ranger barcodes", {
    inputs <- get_cellranger_test_inputs()
    directory <- inputs$directories[1L]
    barcodes <- data.table::fread(
        file.path(directory, "barcodes.tsv.gz"),
        header = FALSE,
        colClasses = "character"
    )[[1L]]
    expected_barcodes <- c(
        paste0("b1_", barcodes),
        paste0("b2_", barcodes)
    )

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = rep(directory, 2L),
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame
    ))

    expect_identical(
        colnames(get_response_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        colnames(get_grna_matrix(sceptre_object)),
        expected_barcodes
    )
    expect_identical(
        rownames(get_cell_covariates(sceptre_object)),
        expected_barcodes
    )
})


test_that("Cell Ranger barcodes agree with named extra covariates", {
    inputs <- get_cellranger_test_inputs()
    directory <- inputs$directories[1L]
    barcodes <- data.table::fread(
        file.path(directory, "barcodes.tsv.gz"),
        header = FALSE,
        colClasses = "character"
    )[[1L]]
    extra_covariates <- data.frame(covariate = seq_along(barcodes))
    rownames(extra_covariates) <- barcodes

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = directory,
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame,
        extra_covariates = extra_covariates
    ))
    expect_identical(
        rownames(get_cell_covariates(sceptre_object)),
        barcodes
    )

    rownames(extra_covariates) <- paste0("mismatch_", barcodes)
    expect_error(
        suppressMessages(import_data_from_cellranger(
            directories = directory,
            moi = "high",
            grna_target_data_frame = inputs$grna_target_data_frame,
            extra_covariates = extra_covariates
        )),
        paste0(
            "provided cell barcodes in the `response_matrix` and ",
            "`extra_covariates`"
        ),
        fixed = TRUE
    )
})


test_that("multi-directory barcodes agree with prefixed extra covariates", {
    inputs <- get_cellranger_test_inputs()
    raw_barcodes <- unlist(
        lapply(inputs$directories, function(directory) {
            data.table::fread(
                file.path(directory, "barcodes.tsv.gz"),
                header = FALSE,
                colClasses = "character"
            )[[1L]]
        }),
        use.names = FALSE
    )
    prefixed_barcodes <- unlist(
        Map(
            function(directory, batch_id) {
                barcodes <- data.table::fread(
                    file.path(directory, "barcodes.tsv.gz"),
                    header = FALSE,
                    colClasses = "character"
                )[[1L]]
                paste0("b", batch_id, "_", barcodes)
            },
            inputs$directories,
            seq_along(inputs$directories)
        ),
        use.names = FALSE
    )
    extra_covariates <- data.frame(
        covariate = seq_along(prefixed_barcodes),
        row.names = prefixed_barcodes
    )

    sceptre_object <- suppressMessages(import_data_from_cellranger(
        directories = inputs$directories,
        moi = "high",
        grna_target_data_frame = inputs$grna_target_data_frame,
        extra_covariates = extra_covariates
    ))
    expect_identical(
        rownames(get_cell_covariates(sceptre_object)),
        prefixed_barcodes
    )

    rownames(extra_covariates) <- raw_barcodes
    expect_error(
        suppressMessages(import_data_from_cellranger(
            directories = inputs$directories,
            moi = "high",
            grna_target_data_frame = inputs$grna_target_data_frame,
            extra_covariates = extra_covariates
        )),
        paste0(
            "provided cell barcodes in the `response_matrix` and ",
            "`extra_covariates`"
        ),
        fixed = TRUE
    )
})


test_that("Cell Ranger barcode counts must match matrix cell counts", {
    inputs <- get_cellranger_test_inputs()
    directory <- file.path(tempdir(), "cellranger_bad_barcodes")
    unlink(directory, recursive = TRUE)
    copy_cellranger_input_files(inputs$directories[1L], directory)
    writeLines("cell_1", file.path(directory, "barcodes.tsv"))

    expect_error(
        suppressMessages(import_data_from_cellranger(
            directories = directory,
            moi = "high",
            grna_target_data_frame = inputs$grna_target_data_frame
        )),
        "contains 1 barcode, but its matrix contains 242 cells",
        fixed = TRUE
    )
})

test_that("vector collapse preserves target spans and rejects conflicting mappings", {
    guides <- matrix(
        1:12, nrow = 3L,
        dimnames = list(c("g1", "g2", "g3"), NULL)
    )
    targets <- data.frame(
        grna_id = rownames(guides),
        vector_id = c("v2", "v1", "v2"),
        grna_target = c("A", "B", "A"),
        chr = c("chr1", "chr2", "chr1"),
        start = c(130L, 200L, 100L),
        end = c(150L, 210L, 120L),
        sequence = c("AAA", "CCC", "GGG")
    )
    object <- import_data(guides, guides, targets, moi = "low")
    collapsed <- object@grna_target_data_frame
    expect_identical(collapsed$grna_id, rownames(get_grna_matrix(object)))
    expect_identical(collapsed$grna_id, c("v2", "v1"))
    expect_identical(collapsed$grna_target, c("A", "B"))
    expect_identical(collapsed$chr, c("chr1", "chr2"))
    expect_identical(collapsed$start, c(100L, 200L))
    expect_identical(collapsed$end, c(150L, 210L))

    targets$chr[3L] <- "chr2"
    expect_error(collapse_grna_target_data_frame(targets), "chromosome")
    targets$grna_target[3L] <- "B"
    expect_error(collapse_grna_target_data_frame(targets), "nested")
})
