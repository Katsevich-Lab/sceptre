# The inputs and the list of cases are part of what the reference files
# record: a changed input would otherwise look like changed behavior, and a
# dropped case would silently stop being checked.
test_that("inputs are unchanged", {
    expect_equal(
        reference_differences(
            jsonlite::fromJSON(
                jsonlite::toJSON(reference_input_digests(input_dir), auto_unbox = FALSE),
                simplifyVector = FALSE
            ),
            manifest$inputs,
            0,
            "inputs"
        ),
        character()
    )
})

test_that("every case has a reference file, and every reference file a case", {
    expect_setequal(
        vapply(manifest$cases, function(entry) entry$case, ""),
        names(consistency_cases())
    )
})

test_that("two workers give the serial results", {
    skip_on_os("windows")
    setting <- consistency_workflow_settings()$high_complement_crt
    run <- function(parallel) {
        observation <- consistency_seeded(function() {
            consistency_run_workflow(setting, parallel = parallel)
        })
        observation <- consistency_sort_precomputations(observation)
        if (waive_internal) consistency_public(observation) else observation
    }
    expect_equal(
        consistency_differences(run(parallel = TRUE), run(parallel = FALSE), 0),
        character()
    )
})

# Each group of cases has its test file, so deleting one cannot silently drop
# its cases.
test_that("every group of cases has a test file", {
    groups <- unique(vapply(consistency_cases(), `[[`, "", "group"))
    expect_setequal(
        paste0("test-", gsub("_", "-", groups), ".R"),
        setdiff(list.files(test_path(), "^test-.*[.]R$"), "test-inputs.R")
    )
})
