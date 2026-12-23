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
        expect_error(
            f(object, BPPARAM = BiocParallel::SerialParam(), n_processors = 2),
            "either"
        )
    }
    expect_error(assign_grnas(object, n_processors = 2.5), "n_processors")
    for (bad in list(NA, c(TRUE, FALSE), "TRUE")) {
        expect_error(assign_grnas(object, parallel = bad), "single logical")
    }
})

test_that("legacy worker settings warn and select the platform backend", {
    expected <- if (.Platform$OS.type == "windows") {
        "SnowParam"
    } else {
        "MulticoreParam"
    }
    expect_warning(
        backend <- resolve_bpparam(NULL, TRUE, 2, legacy_args_supplied = TRUE),
        "BPPARAM"
    )
    expect_equal(class(backend)[[1L]], expected)
    expect_equal(BiocParallel::bpnworkers(backend), 2L)

    # With five available cores, half rounded down gives two workers.
    # Applying the user's fraction twice would give just one.
    withr::local_options(
        parallelly.availableCores.methods = "custom",
        parallelly.availableCores.custom = function() 5L,
        parallelly.availableCores.fraction = 0.5
    )
    expect_warning(
        auto <- resolve_bpparam(NULL, TRUE, "auto", TRUE),
        "BPPARAM"
    )
    expect_equal(BiocParallel::bpnworkers(auto), 2L)

    # Older scripts pass TRUE and 2 without naming parallel and n_processors.
    # Check that these calls still give the same assignments as a serial run.
    inputs <- refactor_make_inputs()
    object <- refactor_import(inputs, refactor_case_definitions()$high_perm)
    object <- set_analysis_parameters(
        object,
        discovery_pairs = inputs$discovery_pairs,
        seed = 37L
    )
    expect_warning(
        legacy <- assign_grnas(
            object,
            "mixture",
            FALSE,
            TRUE,
            2,
            tempdir(),
            formula_object = ~1
        ),
        "BPPARAM"
    )
    current <- assign_grnas(
        object,
        "mixture",
        print_progress = FALSE,
        formula_object = ~1
    )
    expect_identical(
        legacy@initial_grna_assignment_list,
        current@initial_grna_assignment_list
    )
})

# Run the same screen with each worker configuration and a fixed seed.
# Use several responses and gRNA groups so workers can split both the
# model fits and the association tests in the conditional randomization test.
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
    # Start the workers ourselves to check that sceptre leaves them running.
    # A task log confirms that sceptre actually used these workers.
    directory <- withr::local_tempdir()
    backend <- BiocParallel::SnowParam(2, log = TRUE, logdir = directory)
    BiocParallel::bpstart(backend)
    on.exit(BiocParallel::bpstop(backend), add = TRUE)
    expect_worker_agreement(backend)
    expect_true(BiocParallel::bpisup(backend))

    expect_true(length(list.files(directory)) > 0L)
})

test_that("newly forked workers share the parent's permutation draws", {
    skip_on_os("windows")
    parent <- Sys.getpid()
    draw <- get_synthetic_permutation_idxs
    local_mocked_bindings(get_synthetic_permutation_idxs = function(...) {
        if (Sys.getpid() != parent) {
            stop("A forked worker regenerated the permutation draws")
        }
        draw(...)
    })
    expect_worker_agreement(BiocParallel::MulticoreParam(2))
})

test_that("forked worker pools reproduce serial results with their own draws", {
    skip_on_os("windows")
    # Both settings send data to workers through sockets, even on Unix.
    expect_worker_agreement(BiocParallel::MulticoreParam(2, fallback = FALSE))
    backend <- BiocParallel::MulticoreParam(2)
    BiocParallel::bpstart(backend)
    on.exit(BiocParallel::bpstop(backend), add = TRUE)
    expect_worker_agreement(backend)
})

test_that("serialized workers reopen ondisc counts before reading a row", {
    skip_if_not_installed("ondisc")
    inputs <- refactor_make_inputs()
    # Use the full Windows path so ondisc cannot mistake the tilde in a
    # short name like RUNNER~1 for the user's home directory.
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
