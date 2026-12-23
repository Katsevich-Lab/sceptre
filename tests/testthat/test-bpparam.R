test_that("worker controls reject invalid and conflicting settings", {
    object <- refactor_import(
        refactor_make_inputs(),
        refactor_case_definitions()$high_perm
    )
    for (f in list(
        assign_grnas,
        run_calibration_check,
        run_power_check,
        run_discovery_analysis
    )) {
        expect_error(f(object, BPPARAM = 2L), "BiocParallelParam")
        expect_error(f(object, n_processors = 2.5), "n_processors")
        expect_error(
            f(object, BPPARAM = BiocParallel::SerialParam(), n_processors = 2),
            "either"
        )
    }
})

# Exercise all four entry points with the analysis seed fixed. Use several
# responses and guide groups so both phases of the CRT can split the work.
worker_analysis <- function(case, backend) {
    inputs <- refactor_make_inputs()
    pairs <- expand.grid(
        grna_target = c("A", "B"),
        response_id = c("r8", "r1", "r6", "r5", "r7"),
        stringsAsFactors = FALSE
    )
    suppressMessages(
        refactor_import(inputs, case) |>
            set_analysis_parameters(
                discovery_pairs = pairs,
                positive_control_pairs = inputs$positive_control_pairs,
                formula_object = ~ batch + z,
                grna_integration_strategy = "singleton",
                control_group = case$control,
                resampling_mechanism = case$mechanism,
                seed = 37L
            ) |>
            assign_grnas(
                method = "mixture",
                formula_object = ~1,
                print_progress = FALSE,
                BPPARAM = backend
            ) |>
            run_qc(
                response_n_umis_range = c(0, 1),
                response_n_nonzero_range = c(0, 1),
                n_nonzero_trt_thresh = 7L,
                n_nonzero_cntrl_thresh = 7L
            ) |>
            run_calibration_check(
                n_calibration_pairs = 6L,
                calibration_group_size = 2L,
                print_progress = FALSE,
                BPPARAM = backend
            ) |>
            run_power_check(print_progress = FALSE, BPPARAM = backend) |>
            run_discovery_analysis(
                output_amount = 3L,
                print_progress = FALSE,
                BPPARAM = backend
            )
    )
}

expect_worker_agreement <- function(backend) {
    cases <- refactor_case_definitions()
    for (case in list(cases$low_nt_perm, cases$high_complement_crt)) {
        serial <- worker_analysis(case, BiocParallel::SerialParam())
        parallel <- worker_analysis(case, backend)
        expect_true(any(startsWith(names(serial@discovery_result), "z_null_")))
        for (slot in c(
            "initial_grna_assignment_list",
            "negative_control_pairs",
            "calibration_result",
            "power_result",
            "discovery_result",
            "response_precomputations"
        )) {
            expect_identical(
                methods::slot(parallel, slot),
                methods::slot(serial, slot),
                info = paste(case$mechanism, slot)
            )
        }
    }
}

test_that("socket workers reproduce serial assignments, fits and resampled statistics", {
    skip_on_cran()
    # Reuse the same R processes across stages. Each loads the installed package.
    backend <- BiocParallel::SnowParam(2)
    BiocParallel::bpstart(backend)
    on.exit(BiocParallel::bpstop(backend), add = TRUE)
    expect_worker_agreement(backend)
    expect_true(BiocParallel::bpisup(backend))

    # An accidental serial fallback would also give identical results.
    pids <- run_batches(
        1:2,
        function(batch, print_progress) Sys.getpid(),
        backend,
        FALSE,
        tempdir(),
        "pid"
    )
    expect_false(Sys.getpid() %in% unlist(pids))
})

test_that("forked workers reproduce serial assignments, fits and resampled statistics", {
    skip_on_os("windows")
    expect_worker_agreement(BiocParallel::MulticoreParam(2))
})

test_that("persistent fork workers regenerate permutation draws", {
    skip_on_os("windows")
    inputs <- refactor_make_inputs()
    object <- suppressMessages(refactor_prepare(
        inputs,
        refactor_case_definitions()$low_complement_perm
    ))
    run <- function(backend) {
        suppressMessages(run_discovery_analysis(
            object,
            output_amount = 3L,
            print_progress = FALSE,
            BPPARAM = backend
        ))@discovery_result
    }
    serial <- run(NULL)
    # Both modes serialize the task even though the workers are forked.
    started <- BiocParallel::MulticoreParam(2)
    BiocParallel::bpstart(started)
    tryCatch(
        expect_identical(run(started), serial),
        finally = BiocParallel::bpstop(started)
    )
    expect_identical(
        run(BiocParallel::MulticoreParam(2, fallback = FALSE)),
        serial
    )
})

test_that("serialized workers reopen ondisc counts before reading a row", {
    skip_if_not_installed("ondisc")
    inputs <- refactor_make_inputs()
    # ondisc expands the tilde in Windows short paths such as RUNNER~1.
    directory <- prepare_directory_to_write(withr::local_tempdir())
    path <- file.path(directory, "response.odm")
    counts <- ondisc::create_odm_from_r_matrix(
        methods::as(inputs$response_matrix, "RsparseMatrix"),
        path,
        chunk_size = 100L
    )
    sent <- counts_for_workers(counts, BiocParallel::SnowParam(2))
    received <- unserialize(serialize(sent, NULL))
    expect_equal(
        load_row(open_worker_counts(received), "r5"),
        load_row(counts, "r5")
    )
})
