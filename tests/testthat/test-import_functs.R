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
    cell_ids <- paste0("cell_", seq_len(ncol(response)))
    expect_identical(colnames(response), cell_ids)
    expect_identical(colnames(get_grna_matrix(sceptre_object)), cell_ids)
    expect_identical(rownames(get_cell_covariates(sceptre_object)), cell_ids)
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

test_that("a supplied cell axis is shared by both assays and the covariates", {
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    response <- inputs$response_matrix
    guides <- inputs$grna_matrix

    # Reverse the example IDs to make their order easy to distinguish.
    cell_ids <- rev(colnames(response))

    # Leave response columns unnamed. In each iteration, only the guide
    # matrix or the covariate table supplies cell IDs.
    colnames(response) <- NULL
    for (named_input in c("guides", "covariates")) {
        covariates <- inputs$extra_covariates
        colnames(guides) <- if (named_input == "guides") cell_ids else NULL
        rownames(covariates) <- if (named_input == "covariates") cell_ids else NULL
        object <- import_data(
            response, guides, inputs$grna_target_data_frame,
            moi = "low", extra_covariates = covariates
        )
        expect_s4_class(object@data, "SingleCellExperiment")
        expect_identical(SingleCellExperiment::altExpNames(object@data), "grna")
        expect_true(methods::validObject(object))

        # All three getters must return the supplied cell IDs in order.
        expect_identical(colnames(get_response_matrix(object)), cell_ids)
        expect_identical(colnames(get_grna_matrix(object)), cell_ids)
        expect_identical(rownames(get_cell_covariates(object)), cell_ids)
    }
})

test_that("only automatic row numbers give way to generated cell IDs", {
    data(lowmoi_example_data)
    response <- lowmoi_example_data$response_matrix
    guides <- lowmoi_example_data$grna_matrix
    colnames(response) <- colnames(guides) <- NULL
    covariates <- lowmoi_example_data$extra_covariates
    numbers <- as.character(seq_len(ncol(response)))

    # Both tables display 1, 2, ... Only the second supplies cell IDs.
    for (ids in list(NULL, numbers)) {
        rownames(covariates) <- ids
        expected <- if (is.null(ids)) paste0("cell_", numbers) else ids
        for (backed in c(FALSE, TRUE)) {
            if (backed && !requireNamespace("ondisc", quietly = TRUE)) next
            object <- import_data(
                response, guides, lowmoi_example_data$grna_target_data_frame,
                moi = "low", extra_covariates = covariates, use_ondisc = backed,
                directory_to_write = tempfile()
            )
            expect_identical(rownames(get_cell_covariates(object)), expected)
            if (!backed) {
                expect_identical(colnames(get_response_matrix(object)), expected)
                expect_identical(colnames(get_grna_matrix(object)), expected)
            }
        }
    }
})

test_that("explicit sequential cell IDs are checked before computing covariates", {
    data(lowmoi_example_data)
    inputs <- lowmoi_example_data
    covariates <- inputs$extra_covariates

    # Explicitly supply IDs that look like R's automatic row numbers
    # but deliberately conflict with the response matrix cell IDs.
    rownames(covariates) <- as.character(seq_len(nrow(covariates)))

    # Both in-memory and on-disk imports must reject the mismatch before
    # computing covariates can replace the row names with response matrix IDs.
    for (backed in c(FALSE, TRUE)) {
        expect_error(
            import_data(
                inputs$response_matrix, inputs$grna_matrix,
                inputs$grna_target_data_frame, moi = "low",
                extra_covariates = covariates, use_ondisc = backed,
                directory_to_write = tempfile()
            ),
            "provided cell barcodes in the `response_matrix` and `extra_covariates`",
            fixed = TRUE
        )
    }
})

test_that("Cell Ranger imports agree on vector counts and maximum assignment inputs", {
    inputs <- get_cellranger_test_inputs()
    targets <- inputs$grna_target_data_frame
    targets$vector_id <- ifelse(
        targets$grna_target == "non-targeting", targets$grna_id,
        paste0(targets$grna_target, "_v1")
    )
    directory <- withr::local_tempdir()
    import <- function(mapping, backed) {
        suppressMessages(import_data_from_cellranger(
            inputs$directories, "high", mapping, use_ondisc = backed,
            directory_to_write = directory, metadata = list(genome_build = "GRCh38")
        ))
    }

    repeated <- rbind(targets, targets[1L, ])
    for (backed in c(FALSE, TRUE)) {
        if (backed && !requireNamespace("ondisc", quietly = TRUE)) next
        expect_error(import(repeated, backed), "Repeated IDs", fixed = TRUE)
        expect_error(import(transform(targets, vector_id = "nt&A"), backed), "ampersand")
        expect_length(list.files(directory), 0L)

        object <- import(targets, backed)
        expect_identical(S4Vectors::metadata(object@data)$genome_build, "GRCh38")
        symbols <- SummarizedExperiment::rowData(object@data)$gene_name
        expect_length(symbols, nrow(object@data))
        raw <- SingleCellExperiment::altExp(object@data, "grna")
        expect_setequal(rownames(raw), targets$grna_id)
        counts <- as.matrix(get_grna_matrix(object))
        expect_identical(rownames(counts), unique(targets$vector_id))
        covariates <- get_cell_covariates(object)
        expect_equal(covariates$grna_n_umis, unname(colSums(counts)))
        expect_equal(covariates$grna_n_nonzero, unname(colSums(counts > 0)))

        # Sum the original guides independently as a reference for both modes.
        if (!backed) {
            guides <- as.matrix(SummarizedExperiment::assay(raw, "counts"))
            expected <- rowsum(guides[targets$grna_id, ], targets$vector_id, reorder = FALSE)
            expected_symbols <- symbols
            memory_maxima <- object@import_grna_assignment_info
        } else {
            expect_identical(symbols, expected_symbols)
            expect_equal(object@import_grna_assignment_info, memory_maxima)
        }
        expect_equal(unname(counts), unname(expected))
    }
})

test_that("matrix import keeps the original annotations in count matrix order", {
    response <- rbind(r1 = 1:3, r2 = 3:1)
    guides <- rbind(g1 = 2:4, g2 = 4:2, g3 = 1:3)
    targets <- data.frame(
        grna_id = c("g3", "g1"),
        grna_target = c("non-targeting", "A"),
        spacer = c("AC", "TG")
    )
    import <- function(metadata) {
        import_data(
            response, guides, targets, "low",
            response_names = c("MT-A", "B"), metadata = metadata
        )
    }
    expect_error(import("GRCh38"), "named list")
    expect_error(import(list("GRCh38")), "nonblank")
    expect_error(import(list(a = 1, a = 2)), "unique")

    sceptre_object <- import(list(genome_build = "GRCh38"))
    sce <- sceptre_object@data
    expect_identical(S4Vectors::metadata(sce), list(genome_build = "GRCh38"))
    expect_identical(SummarizedExperiment::rowData(sce)$gene_name, c("MT-A", "B"))
    annotations <- SummarizedExperiment::rowData(SingleCellExperiment::altExp(sce, "grna"))
    expect_identical(rownames(annotations), rownames(guides))
    expect_identical(annotations$spacer, c("TG", NA, "AC"))
    expect_identical(annotations$grna_target, c("A", NA, "non-targeting"))
    expect_false("genome_build" %in% names(get_cell_covariates(sceptre_object)))
})
