# Keep the original positional arguments and translate them once at entry.
# NULL means serial execution throughout the analysis, including automatic
# guide assignment when users go straight to an analysis function.
resolve_bpparam <- function(
    BPPARAM,
    parallel,
    n_processors,
    legacy_args_supplied
) {
    if (!is.logical(parallel) || length(parallel) != 1L || is.na(parallel)) {
        stop("`parallel` should be a single logical value.")
    }
    if (
        !identical(n_processors, "auto") &&
            (!is.numeric(n_processors) ||
                length(n_processors) != 1L ||
                !is.finite(n_processors) ||
                n_processors < 2 ||
                n_processors > .Machine$integer.max ||
                n_processors != floor(n_processors))
    ) {
        stop(
            "`n_processors` should be set to the string 'auto' or an integer greater than or equal to 2."
        )
    }
    if (!is.null(BPPARAM)) {
        if (!methods::is(BPPARAM, "BiocParallelParam")) {
            stop("`BPPARAM` must be a BiocParallelParam object or NULL.")
        }
        if (parallel || !identical(n_processors, "auto")) {
            stop("Use either `BPPARAM` or `parallel` and `n_processors`.")
        }
        if (!is.na(BiocParallel::bpresultdir(BPPARAM))) {
            stop(
                "Leave `resultdir` unset so BiocParallel returns results to sceptre."
            )
        }
    }
    if (legacy_args_supplied) {
        .Deprecated(
            old = "parallel and n_processors",
            new = "BPPARAM",
            msg = paste0(
                "`parallel` and `n_processors` are deprecated. ",
                "Use `BPPARAM`, for example `BPPARAM = BiocParallel::SnowParam(2)`."
            )
        )
    }
    if (!parallel) {
        if (methods::is(BPPARAM, "SerialParam")) {
            return(NULL)
        }
        return(BPPARAM)
    }

    # Apply the fraction exactly once. Older parallelly versions do not
    # accept a fraction argument, and newer ones read the option themselves.
    if (identical(n_processors, "auto")) {
        fraction <- getOption("parallelly.availableCores.fraction", 0.5)
        cores <- withr::with_options(
            list(parallelly.availableCores.fraction = 1),
            parallelly::availableCores(logical = FALSE)
        )
        n_processors <- max(1L, floor(cores * fraction))
    }
    if (.Platform$OS.type == "windows") {
        return(BiocParallel::SnowParam(workers = as.integer(n_processors)))
    }
    BiocParallel::MulticoreParam(workers = as.integer(n_processors))
}


# A serialized ondisc matrix loses its C++ row pointer. Send the backing
# file path so each worker can open the counts once per batch.
counts_for_workers <- function(counts, BPPARAM, response_ids = NULL) {
    if (is.null(BPPARAM)) {
        return(counts)
    }
    if (methods::is(counts, "odm")) {
        return(counts@h5_file)
    }

    # Limit the copy sent to each worker when at most half the responses
    # are needed. For larger sets avoid making another large matrix here.
    if (!is.null(response_ids) && length(response_ids) <= nrow(counts) / 2) {
        return(methods::as(
            counts[as.character(response_ids), , drop = FALSE],
            "RsparseMatrix"
        ))
    }
    counts
}


# Accept the matrix or file path returned by counts_for_workers().
open_worker_counts <- function(counts) {
    if (is.character(counts)) {
        return(ondisc::initialize_odm_from_backing_file(counts))
    }
    counts
}


# Keep consecutive IDs together so combining batches preserves the serial
# order of assignments, cached fits and results with tied p-values.
partition_ids <- function(ids, workers) {
    if (workers <= 1L || length(ids) <= 1L) {
        return(list(ids))
    }
    n <- min(length(ids), workers)
    unname(split(ids, cut(seq_along(ids), n, labels = FALSE)))
}


# The batch functions are nested inside the analyses. Give them only the
# named inputs in ... so a socket worker never receives the enclosing
# analysis, its backend, or a second copy of the counts.
run_batches <- function(
    ids,
    FUN,
    BPPARAM,
    print_progress,
    log_dir,
    analysis_type,
    ...,
    n_fit_batches = 0L
) {
    environment(FUN) <- list2env(list(...), parent = environment(run_batches))
    if (is.null(BPPARAM)) {
        return(list(FUN(list(ids = ids), print_progress)))
    }

    # When R keeps source references they can include whole package files.
    FUN <- utils::removeSource(FUN)
    workers <- BiocParallel::bpnworkers(BPPARAM)
    groups <- partition_ids(ids, workers)
    paths <- rep(list(NULL), length(groups))
    if (print_progress) {
        directory <- file.path(log_dir, "sceptre_logs")
        if (!dir.exists(directory)) {
            dir.create(directory, recursive = TRUE)
        }
        directory <- normalizePath(directory, mustWork = TRUE)
        paths <- file.path(
            directory,
            paste0(analysis_type, "_", seq_along(groups), ".out")
        )
        # Keep this run's CRT fit messages. The guide tests can need more
        # logs than the fits, so clear any additional logs from prior runs.
        file.create(paths[seq_along(paths) > n_fit_batches])
        if (n_fit_batches == 0L) {
            message(
                "Writing progress to ",
                file.path(directory, paste0(analysis_type, "_*.out"))
            )
        }
    }
    batches <- Map(
        function(ids, path) list(ids = ids, path = path),
        groups,
        paths
    )
    # Transient fork workers collect unrelated mcparallel() jobs. Use
    # BiocParallel's regular pool for this call, preserving serial fallback
    # for a single worker or a nested call.
    options <- BiocParallel::bpoptions()
    if (
        methods::is(BPPARAM, "MulticoreParam") &&
            workers > 1L &&
            BiocParallel::bpschedule(BPPARAM)
    ) {
        options <- BiocParallel::bpoptions(fallback = FALSE)
    }
    BiocParallel::bplapply(
        batches,
        FUN,
        print_progress = print_progress,
        BPPARAM = BPPARAM,
        BPOPTIONS = options
    )
}
