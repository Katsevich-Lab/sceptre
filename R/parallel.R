# Keep the original positional arguments and translate them once at entry.
# NULL means serial execution throughout the analysis, including automatic
# guide assignment when users go straight to an analysis function.
resolve_bpparam <- function(BPPARAM, parallel, n_processors) {
    check_parallel_supported(parallel)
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
        if (methods::is(BPPARAM, "SerialParam")) {
            return(NULL)
        }
        return(BPPARAM)
    }
    if (!parallel) {
        return(NULL)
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
    BiocParallel::MulticoreParam(workers = as.integer(n_processors))
}


# A fresh MulticoreParam normally forks at dispatch. A running pool, or
# MulticoreParam(fallback = FALSE), receives serialized arguments instead.
shares_memory <- function(BPPARAM) {
    is.null(BPPARAM) ||
        (methods::is(BPPARAM, "MulticoreParam") &&
            !BiocParallel::bpisup(BPPARAM) &&
            BiocParallel::bpfallback(BPPARAM))
}


# A serialized ondisc matrix loses its C++ row pointer. Send the backing
# file path so each worker can open the counts once per batch.
counts_for_workers <- function(counts, BPPARAM, response_ids = NULL) {
    if (shares_memory(BPPARAM)) {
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


# Run a package function on each batch. Pass its inputs explicitly through
# ... so socket workers do not receive the caller's entire sceptre_object.
# Each function returns a list or table, including when all fits are cached.
run_batches <- function(
    ids,
    FUN,
    BPPARAM,
    print_progress,
    log_dir,
    analysis_type,
    ...,
    append = FALSE
) {
    if (is.null(BPPARAM)) {
        return(list(FUN(list(ids = ids), print_progress, ...)))
    }

    groups <- partition_ids(ids, BiocParallel::bpnworkers(BPPARAM))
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
        # CRT association updates follow the response fits in the same logs.
        if (!append) {
            file.create(paths)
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
    results <- tryCatch(
        BiocParallel::bplapply(
            batches,
            FUN,
            print_progress = print_progress,
            ...,
            BPPARAM = BPPARAM
        ),
        bplist_error = BiocParallel::bpresult,
        error = function(cnd) {
            stop(
                "Parallel processing failed. A worker may have exited unexpectedly. ",
                conditionMessage(cnd),
                call. = FALSE
            )
        }
    )
    check_worker_results(results)
}


# A worker error can leave other batches unevaluated. Report the original
# error before combining any results, even with stop.on.error = FALSE.
check_worker_results <- function(res) {
    failed <- which(vapply(res, inherits, logical(1), what = "error"))
    if (length(failed)) {
        skipped <- vapply(
            res[failed],
            inherits,
            logical(1),
            what = "unevaluated_error"
        )
        i <- failed[order(skipped)[1L]]
        stop(
            "Parallel worker ",
            i,
            " failed: ",
            conditionMessage(res[[i]]),
            call. = FALSE
        )
    }
    missing_results <- which(vapply(res, is.null, logical(1)))
    if (length(missing_results)) {
        stop(
            "Parallel worker ",
            missing_results[1L],
            " returned no result.",
            call. = FALSE
        )
    }
    res
}
