test_that("the SCE API extends the frozen names and signatures", {
    snapshot <- reference_read_json(file.path(reference_folder, "api", "api.json"))
    frozen <- reference_decode(snapshot$observation)$value
    current <- consistency_case_api()$value
    expect_identical(
        current$exports,
        sort(c(frozen$exports, "import_data_from_sce", "updateObject"), method = "radix")
    )
    # Each existing importer gains one trailing optional argument.
    expected <- frozen$formals
    for (name in screen_importers) {
        expected[[name]]$metadata <- "list()"
    }
    expect_identical(current$formals[frozen$exports], expected)
    expect_identical(
        current$formals$import_data_from_sce,
        list(sce = "", moi = "")
    )
    expect_identical(current$formals$updateObject, list(object = "", ... = "", verbose = "FALSE"))
    expect_identical(current$methods$print, frozen$methods$print)
    # Bioconductor imports register a two-argument plot generic. The local
    # method still accepts the same x, y and ... arguments.
    expect_identical(
        current$methods$plot[["sceptre_object#ANY"]],
        frozen$methods$plot[["sceptre_object"]]
    )
    slots <- reference_decode(snapshot$internal[["value$internal"]])$slots
    old_screen_slots <- c("response_matrix", "grna_matrix", "covariate_data_frame")
    expect_identical(
        current$internal$slots,
        c(data = "SingleCellExperiment", slots[!names(slots) %in% old_screen_slots])
    )
})
