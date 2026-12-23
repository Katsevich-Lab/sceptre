# Use five eligible pairs so that both workers have responses to analyze.
worker_error_object <- function() {
    inputs <- refactor_make_inputs()
    inputs$discovery_pairs <- data.frame(
        grna_target = "A",
        response_id = c("r1", "r5", "r6", "r7", "r8")
    )
    object <- suppressMessages(refactor_prepare(
        inputs,
        refactor_case_definitions()$low_complement_perm
    ))
    expect_identical(object@n_ok_discovery_pairs, 5L)
    object
}

test_that("a failing parallel worker reports its original error", {
    skip_on_os("windows")
    parent <- Sys.getpid()
    local_mocked_bindings(perform_response_precomputation = function(...) {
        if (Sys.getpid() != parent) {
            stop("Controlled worker failure")
        }
        stop("The test expected this call in a worker process")
    })
    object <- worker_error_object()
    expect_error(
        suppressMessages(run_discovery_analysis(
            object,
            BPPARAM = BiocParallel::MulticoreParam(2),
            print_progress = FALSE
        )),
        "Controlled worker failure",
        fixed = TRUE
    )
})

test_that("a parallel worker that exits without replying cannot drop results", {
    skip_on_os("windows")
    # Run the analysis in a separate R process so the test runner can
    # check the outcome after one of the analysis workers dies.
    flag <- file.path(withr::local_tempdir(), "killed")
    object <- worker_error_object()
    job <- parallel::mcparallel({
        parent <- Sys.getpid()
        original <- perform_response_precomputation
        local_mocked_bindings(perform_response_precomputation = function(...) {
            # Only the first worker to create the directory exits.
            if (
                Sys.getpid() != parent && dir.create(flag, showWarnings = FALSE)
            ) {
                tools::pskill(Sys.getpid(), signal = 9L)
            }
            original(...)
        })
        # BiocParallel can warn that a worker did not reply before raising
        # the error. A warning alone must never make this test pass.
        suppressWarnings(tryCatch(
            suppressMessages(run_discovery_analysis(
                object,
                BPPARAM = BiocParallel::MulticoreParam(2),
                print_progress = FALSE
            )),
            error = identity
        ))
    })
    result <- parallel::mccollect(job)[[1L]]
    expect_true(file.exists(flag))
    expect_s3_class(result, "error")
})
