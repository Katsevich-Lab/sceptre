test_that("forking preserves the caller's other jobs and backend settings", {
    skip_on_os("windows")
    object <- suppressMessages(refactor_prepare(
        refactor_make_inputs(),
        refactor_case_definitions()$low_complement_perm
    ))
    run <- function(...) {
        suppressMessages(run_discovery_analysis(
            object,
            print_progress = FALSE,
            ...
        ))@discovery_result
    }
    serial <- run()
    backend <- BiocParallel::MulticoreParam(2)

    # Leave a result for the caller to collect after both ways of requesting
    # forked workers. Transient workers would collect and discard it.
    job <- parallel::mcparallel(17L)
    tryCatch(
        {
            expect_identical(run(parallel = TRUE, n_processors = 2), serial)
            expect_identical(run(BPPARAM = backend), serial)
        },
        finally = {
            value <- parallel::mccollect(job)
        }
    )
    expect_identical(value[[1L]], 17L)
    expect_true(BiocParallel::bpfallback(backend))
    expect_false(BiocParallel::bpisup(backend))
})

test_that("file-only backends fail before writing any task results", {
    directory <- withr::local_tempdir()
    backend <- BiocParallel::SnowParam(2, resultdir = directory)
    object <- suppressMessages(refactor_prepare(
        refactor_make_inputs(),
        refactor_case_definitions()$low_complement_perm
    ))
    expect_error(
        suppressMessages(run_discovery_analysis(
            object,
            print_progress = FALSE,
            BPPARAM = backend
        )),
        "resultdir"
    )
    expect_length(list.files(directory), 0L)
})

test_that("each CRT log contains only the current run", {
    skip_on_os("windows")
    # The fit uses one batch. Only the guide tests use the second log.
    inputs <- refactor_make_inputs()
    inputs$discovery_pairs <- data.frame(
        grna_target = c("A", "B"),
        response_id = "r5"
    )
    object <- suppressMessages(refactor_prepare(
        inputs,
        refactor_case_definitions()$high_complement_crt
    ))
    directory <- withr::local_tempdir()
    backend <- BiocParallel::MulticoreParam(2)
    for (i in 1:2) {
        suppressMessages(run_discovery_analysis(
            object,
            BPPARAM = backend,
            log_dir = directory
        ))
        logs <- list.files(
            file.path(directory, "sceptre_logs"),
            full.names = TRUE
        )
        expect_length(logs, 2L)
        lines <- unlist(lapply(logs, readLines))
        expect_equal(sum(grepl("Running precomputation", lines)), 1L)
        expect_equal(sum(grepl("Analyzing pairs", lines)), 2L)
    }
})
