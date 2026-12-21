test_that("different guide annotations give one target span and count per vector", {
    # The two entries for g1 in cell 1 are valid matrix coordinates.
    guides <- Matrix::sparseMatrix(
        i = c(1, 1, 2, 3), j = c(1, 1, 1, 2), x = c(1, 2, 4, 5),
        dimnames = list(c("g1", "g2", "g3"), c("c1", "c2")), repr = "T"
    )
    response <- matrix(1:4, 2, dimnames = list(c("r1", "r2"), colnames(guides)))
    targets <- data.frame(
        grna_id = c("g3", "g1", "g2"),
        grna_target = c("Z", "A", "A"),
        vector_id = c("vZ", "vA", "vA"),
        spacer = c("a", "b", "c"),
        chr = "chr1", start = c(90, 50, 10), end = c(110, 70, 30)
    )
    object <- import_data(response, guides, targets, moi = "high")
    vectors <- object@grna_target_data_frame
    expect_identical(vectors$grna_id, c("vZ", "vA"))
    expect_identical(vectors$start, c(90, 10))
    expect_identical(vectors$end, c(110, 70))
    expect_equal(as.matrix(get_grna_matrix(object))["vA", "c1"], 7)

    # A guide row repeated in the mapping would count g1 twice.
    repeated <- rbind(targets, targets[2, ])
    expect_error(import_data(response, guides, repeated, "high"), "Repeated IDs: g1")
    directory <- withr::local_tempdir()
    expect_error(
        import_data(response, guides, repeated, "high",
            use_ondisc = TRUE, directory_to_write = directory
        ),
        "Repeated IDs: g1"
    )
    expect_length(list.files(directory), 0L)

    targets$chr[3] <- "chr2"
    expect_error(import_data(response, guides, targets, "high"), "same chromosome")
})
