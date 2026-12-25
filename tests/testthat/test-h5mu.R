test_that("the file counts guides while the analysis counts vectors", {
    response <- rbind(ENSG1 = 1:4, ENSG2 = 4:1)
    # Explicit zeros in sparse inputs must not count as detections.
    guides <- Matrix::sparseMatrix(
        i = c(1, 1, 1, 2, 3, 3),
        j = c(1, 2, 4, 1, 2, 3),
        x = c(3, 0, 2, 2, 4, 6),
        repr = "R",
        dimnames = list(c("g1", "g2", "nt"), NULL)
    )
    colnames(response) <- colnames(guides) <- c("3", "1", "2", "4")
    targets <- data.frame(
        grna_id = c("nt", "g2", "g1"),
        grna_target = c("non-targeting", "A", "A"),
        vector_id = c("nt", "v", "v"),
        spacer = c("AC", "TT", "GG"),
        chr = c(NA, "chr1", "chr1"),
        start = c(NA, 31, 11),
        end = c(NA, 40, 20)
    )
    batch <- factor(c("a", "b", "b", "a"), levels = c("b", "a"))
    sceptre_object <- import_data(
        response,
        guides,
        targets,
        "low",
        extra_covariates = data.frame(batch = batch),
        response_names = c("MT-A", "B"),
        metadata = list(genome_build = "GRCh38")
    )
    file <- tempfile(fileext = ".h5mu")
    write_screen(sceptre_object@data, file)
    expect_error(write_screen(sceptre_object@data, file), "already exists")

    # Check the arrays independently of read_screen(). In the file, the
    # first feature has counts 3 and 2 in cells at positions 0 and 3.
    path <- "mod/grna/X"
    expect_identical(
        rhdf5::h5readAttributes(file, path)[["encoding-type"]],
        "csc_matrix"
    )
    read_array <- function(name) {
        as.vector(rhdf5::h5read(file, paste0(path, "/", name)))
    }
    expect_identical(read_array("data"), c(3L, 2L, 2L, 4L, 6L))
    expect_identical(read_array("indices"), c(0L, 3L, 0L, 1L, 2L))
    expect_identical(read_array("indptr"), c(0L, 2L, 3L, 5L))

    sce <- read_screen(file)
    expect_identical(SingleCellExperiment::altExpNames(sce), "grna")
    expect_identical(SummarizedExperiment::colData(sce)$batch, batch)
    expect_identical(S4Vectors::metadata(sce)$genome_build, "GRCh38")
    raw <- SingleCellExperiment::altExp(sce, "grna")
    expect_equal(
        as.matrix(SummarizedExperiment::assay(raw, "counts")),
        as.matrix(guides)
    )
    expect_identical(
        SummarizedExperiment::rowData(raw)$spacer,
        c("GG", "TT", "AC")
    )
    expect_equal(SummarizedExperiment::rowData(raw)$target_start, c(11, 31, NA))
    expect_equal(SummarizedExperiment::colData(raw)$n_nonzero[1], 2)
    expect_equal(SummarizedExperiment::colData(raw)$n_umis[1], 5)

    # Copying a screen should keep the original mitochondrial fractions,
    # even when the caller never imports it for analysis.
    copy <- tempfile(fileext = ".h5mu")
    write_screen(sce, copy)
    expect_equal(
        as.vector(rhdf5::h5read(copy, "mod/rna/obs/p_mito")),
        (1:4) / 5
    )

    reopened <- import_data_from_sce(sce, "low")
    expect_equal(
        get_cell_covariates(reopened),
        get_cell_covariates(sceptre_object)
    )
    expect_equal(get_cell_covariates(reopened)$grna_n_nonzero[1], 1)
    expect_equal(as.matrix(get_response_matrix(reopened)), response)
    expect_equal(
        as.matrix(get_grna_matrix(reopened)),
        as.matrix(get_grna_matrix(sceptre_object))
    )
})

test_that("maximum assignment breaks ties the same way after reimport", {
    # The guide matrix lists v1 first, but the target table lists v2 first.
    # Each vector has three UMIs in the first cell, so v2 wins the tie.
    counts <- rbind(g1 = c(3, 7, 0), g2 = c(3, 0, 8))
    targets <- data.frame(
        grna_id = c("g2", "g1"),
        grna_target = c("non-targeting", "A"),
        vector_id = c("v2", "v1")
    )
    sceptre_object <- import_data(counts, counts, targets, "low")
    file <- tempfile(fileext = ".h5mu")
    write_screen(sceptre_object@data, file)
    reopened <- import_data_from_sce(read_screen(file), "low")

    assignments <- function(sceptre_object) {
        sceptre_object |>
            set_analysis_parameters(formula_object = ~1) |>
            assign_grnas(method = "maximum", umi_fraction_threshold = 0.4) |>
            get_grna_assignments()
    }
    original <- assignments(sceptre_object)
    expect_true(original["v2", 1])
    expect_equal(assignments(reopened), original)
})

test_that("export rejects missing targets and coordinates without a genome build before writing", {
    counts <- rbind(g1 = c(1, 0), g2 = c(0, 2))
    targets <- data.frame(
        grna_id = c("g1", "g2"),
        grna_target = c("A", "non-targeting"),
        chr = c("1", NA),
        start = c(1, NA),
        end = c(2, NA)
    )
    file <- tempfile(fileext = ".h5mu")
    partial <- import_data(counts, counts, targets[1, ], "low")
    expect_error(write_screen(partial@data, file), "grna_target")
    expect_false(file.exists(file))
    complete <- import_data(counts, counts, targets, "low")
    expect_error(write_screen(complete@data, file), "genome_build")
    expect_false(file.exists(file))
})
