seed_test_object <- function() {
    refactor_import(refactor_make_inputs(), refactor_case_definitions()$low_nt_perm)
}

# Run the steps that sample control pairs and permutation indices.
seed_test_analysis <- function(object) {
    object |>
        sceptre::assign_grnas(
            method = "thresholding",
            threshold = 40,
            print_progress = FALSE
        ) |>
        sceptre::run_qc(
            response_n_umis_range = c(0, 1),
            response_n_nonzero_range = c(0, 1),
            n_nonzero_trt_thresh = 7L,
            n_nonzero_cntrl_thresh = 7L
        ) |>
        sceptre::run_calibration_check(
            n_calibration_pairs = 4L,
            calibration_group_size = 2L,
            print_progress = FALSE
        ) |>
        sceptre::run_discovery_analysis(print_progress = FALSE)
}

test_that("the seed is checked, recorded and printed", {
    object <- seed_test_object()
    for (seed in c(0L, .Machine$integer.max)) {
        expect_identical(set_analysis_parameters(object, seed = seed)@seed, seed)
    }
    for (bad in list(-1, 1.5, NA, c(1, 2), "4", .Machine$integer.max + 1)) {
        expect_error(
            set_analysis_parameters(object, seed = bad),
            "`seed` must be NULL or a single whole number",
            fixed = TRUE
        )
    }
    # An explicit seed must leave the caller's next draw unchanged.
    set.seed(11)
    before <- .Random.seed
    object <- set_analysis_parameters(object, seed = 4)
    expect_identical(.Random.seed, before)
    expect_identical(object@seed, 4L)
    expect_output(
        print(object),
        "Seed: 4",
        fixed = TRUE
    )
})

test_that("a NULL seed is drawn from R's random number generator", {
    object <- seed_test_object()
    set.seed(11)
    first <- set_analysis_parameters(object)
    set.seed(11)
    second <- set_analysis_parameters(object)
    expect_identical(first@seed, second@seed)
    expect_identical(
        first@seed,
        withr::with_seed(11, sample.int(.Machine$integer.max, 1L))
    )
    third <- withr::with_seed(12, set_analysis_parameters(object))
    expect_false(identical(first@seed, third@seed))
})

test_that("set.seed() reproduces an analysis run with the default seed", {
    pairs <- refactor_make_inputs()$discovery_pairs
    run <- function(k) {
        set.seed(k)
        suppressMessages(
            seed_test_object() |>
                set_analysis_parameters(discovery_pairs = pairs) |>
                seed_test_analysis()
        )
    }
    first <- run(5)
    second <- run(5)
    expect_identical(first@seed, second@seed)
    expect_identical(first@negative_control_pairs, second@negative_control_pairs)
    expect_identical(
        as.data.frame(first@calibration_result),
        as.data.frame(second@calibration_result)
    )
    expect_identical(
        as.data.frame(first@discovery_result),
        as.data.frame(second@discovery_result)
    )
})

test_that("the printed seed reproduces a run independently of R's RNG state", {
    pairs <- refactor_make_inputs()$discovery_pairs
    run <- function(seed) {
        suppressMessages(
            seed_test_object() |>
                set_analysis_parameters(discovery_pairs = pairs, seed = seed) |>
                seed_test_analysis()
        )
    }
    first <- withr::with_seed(41, run(NULL))
    replay <- withr::with_seed(42, run(first@seed))
    expect_identical(first@negative_control_pairs, replay@negative_control_pairs)
    expect_identical(as.data.frame(first@discovery_result), as.data.frame(replay@discovery_result))

    # A fixed internal seed would also pass the replay check.
    other <- run(37L)
    expect_false(identical(first@negative_control_pairs, other@negative_control_pairs))
})

test_that("mixture starting values depend on the analysis seed, not the caller's generator", {
    draw <- function(kind) {
        withr::with_seed(11, {
            before <- .Random.seed
            guesses <- get_random_starting_guesses(seed = 37L)
            expect_identical(.Random.seed, before)
            expect_identical(RNGkind()[1L], kind)
            guesses
        }, .rng_kind = kind)
    }
    expect_identical(draw("Mersenne-Twister"), draw("L'Ecuyer-CMRG"))
    expect_false(identical(
        get_random_starting_guesses(seed = 37L),
        get_random_starting_guesses(seed = 38L)
    ))
})

test_that("permutations and CRT draws use the analysis seed", {
    inputs <- refactor_make_inputs()
    screen <- refactor_import(inputs, refactor_case_definitions()$high_complement_crt)
    pairs <- inputs$discovery_pairs[1L, , drop = FALSE]

    # Compare the resampled statistics for one pair. Different draws can
    # give the same p-value, especially when few of them are extreme.
    draw <- function(mechanism, seed) {
        fit <- screen |>
            set_analysis_parameters(
                discovery_pairs = pairs,
                formula_object = ~ batch + z,
                resampling_mechanism = mechanism,
                seed = seed
            ) |>
            assign_grnas(method = "thresholding", threshold = 40, print_progress = FALSE) |>
            run_qc(response_n_umis_range = c(0, 1), response_n_nonzero_range = c(0, 1)) |>
            run_discovery_analysis(output_amount = 3L, print_progress = FALSE)
        result <- as.data.frame(fit@discovery_result)
        unlist(result[startsWith(names(result), "z_null_")], use.names = FALSE)
    }

    for (mechanism in c("permutations", "crt")) {
        first <- suppressMessages(draw(mechanism, 37L))
        replay <- suppressMessages(draw(mechanism, 37L))
        other <- suppressMessages(draw(mechanism, 38L))
        expect_true(any(is.finite(first)))
        expect_identical(replay, first)
        expect_false(identical(other, first))
    }
})
