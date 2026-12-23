test_that("the API adds screen storage, updateObject, seed and BPPARAM", {
    snapshot <- reference_read_json(file.path(reference_folder, "api", "api.json"))
    frozen <- reference_decode(snapshot$observation)$value
    current <- consistency_case_api()$value
    expect_identical(
        current$exports,
        sort(c(frozen$exports, "updateObject"), method = "radix")
    )
    expected_formals <- frozen$formals
    expected_formals$set_analysis_parameters$seed <- "NULL"
    for (name in worker_functions) {
        expected_formals[[name]]$BPPARAM <- "NULL"
    }
    expect_identical(current$formals[frozen$exports], expected_formals)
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
    expected <- c(data = "SingleCellExperiment", slots[!names(slots) %in% old_screen_slots])
    after_alpha <- match("multiple_testing_alpha", names(expected))
    expected <- append(expected, c(seed = "integer"), after = after_alpha)
    expect_identical(current$internal$slots, expected)
})
