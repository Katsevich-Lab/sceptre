check_cases("import")

# The same pinned Hub checkout as the frozen results contains files
# produced independently with Python's mudata library.
screen_fixture <- function(name) {
    file.path(
        dirname(reference_folder),
        "perturb-seq-data-format",
        "conformance",
        name
    )
}

test_that("Python screens retain all modalities and the dataset ID when copied", {
    file <- screen_fixture("valid/types_extra_modality_and_columns.h5mu")
    expect_error(read_screen(file), "main_modality")
    sce <- read_screen(file, main_modality = "rna")
    expect_setequal(
        SingleCellExperiment::altExpNames(sce),
        c("grna", "hashing")
    )
    expect_true(anyNA(SummarizedExperiment::colData(sce)$score))
    copy <- tempfile(fileext = ".h5mu")
    write_screen(sce, copy)
    other <- read_screen(copy, main_modality = "hashing")
    expect_identical(
        S4Vectors::metadata(other)$dataset_id,
        S4Vectors::metadata(sce)$dataset_id
    )
    expect_equal(
        SummarizedExperiment::assay(other, "counts"),
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(sce, "hashing"),
            "counts"
        )
    )
    expect_equal(
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(other, "rna"),
            "counts"
        ),
        SummarizedExperiment::assay(sce, "counts")
    )
})

test_that("read_screen rejects incompatible screens before analysis", {
    invalid <- function(name) {
        screen_fixture(paste0("invalid/screens/", name, ".h5mu"))
    }
    expect_error(read_screen(invalid("cells_in_another_order")), "in order")
    expect_error(read_screen(invalid("duplicate_rna_feature")), "unique")
    expect_error(read_screen(invalid("format_from_the_future")), "data_format")
    expect_error(read_screen(invalid("vector_with_two_targets")), "same target")
    expect_error(
        read_screen(invalid("vector_named_like_another_grna")),
        "another vector"
    )
})
