# Users can specify how to run an analysis with BPPARAM or with the
# deprecated parallel and n_processors arguments. Convert either form
# to a BiocParallelParam object for parallel execution or NULL for
# serial execution.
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

    if (identical(n_processors, "auto")) {
        # By default, sceptre uses half the available physical cores.
        fraction <- getOption("parallelly.availableCores.fraction", 0.5)

        # Newer versions of parallelly apply the fraction automatically.
        # Temporarily set it to 1 so we get the full count on all versions.
        available_cores <- withr::with_options(
            list(parallelly.availableCores.fraction = 1),
            parallelly::availableCores(logical = FALSE)
        )

        n_processors <- max(1L, floor(available_cores * fraction))
    }
    if (.Platform$OS.type == "windows") {
        return(BiocParallel::SnowParam(workers = as.integer(n_processors)))
    }
    BiocParallel::MulticoreParam(workers = as.integer(n_processors))
}


# Can the analysis use data already in this R session's memory?
# By default, MulticoreParam forks workers when bplapply() starts, so
# they inherit that memory. A pool started earlier or created with
# fallback = FALSE receives copies of the inputs through sockets.
can_share_memory <- function(BPPARAM) {
    is.null(BPPARAM) ||
        (methods::is(BPPARAM, "MulticoreParam") &&
            !BiocParallel::bpisup(BPPARAM) &&
            BiocParallel::bpfallback(BPPARAM))
}


# Return the counts a worker needs, or the file path for disk-backed counts.
# Copying an ondisc matrix to another R session loses the C++ pointer it
# uses to read rows. Each worker can open the same file by name instead.
counts_for_workers <- function(counts, BPPARAM, response_ids = NULL) {
    if (is.null(BPPARAM)) {
        return(counts)
    }
    if (methods::is(counts, "odm")) {
        return(counts@h5_file)
    }

    # Selecting rows creates a second matrix. Only make that copy if it
    # cuts the number of rows we send to each worker by at least half.
    if (
        !is.null(response_ids) && length(response_ids) <= nrow(counts) / 2 &&
            !can_share_memory(BPPARAM)
    ) {
        return(methods::as(
            counts[as.character(response_ids), , drop = FALSE],
            "RsparseMatrix"
        ))
    }
    counts
}


# Open disk-backed counts once per batch. In-memory counts are ready to use.
open_worker_counts <- function(counts) {
    if (is.character(counts)) {
        return(ondisc::initialize_odm_from_backing_file(counts))
    }
    counts
}


# Split the IDs into consecutive batches. Joining the results in batch
# order preserves the order of pairs with equal p-values.
partition_ids <- function(ids, workers) {
    if (workers <= 1L || length(ids) <= 1L) {
        return(list(ids))
    }
    n <- min(length(ids), workers)
    unname(split(ids, cut(seq_along(ids), n, labels = FALSE)))
}


# Run FUN on batches of response or gRNA IDs and return one result per
# batch, in order. Serial analyses process all IDs in a single batch.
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
    # R functions can carry along variables from the function in which
    # they were defined. Sending all of them to each worker could copy
    # the entire screen. Give FUN only the inputs named in ... and
    # access to the functions in sceptre.
    environment(FUN) <- list2env(list(...), parent = environment(run_batches))
    if (is.null(BPPARAM)) {
        return(list(FUN(list(ids = ids), print_progress)))
    }

    # R sometimes stores the original source code alongside a function,
    # including the entire file in which it was defined. Remove this extra
    # information before sending the function to workers to save memory.
    FUN <- utils::removeSource(FUN)

    workers <- BiocParallel::bpnworkers(BPPARAM)
    groups <- partition_ids(ids, workers)

    # Give each batch a separate file so workers never write to the same
    # log at the same time.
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
        # The conditional randomization test first fits models by response,
        # then tests pairs by gRNA group. Keep the first step's logs and
        # clear any extra files the second step will use.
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
    BiocParallel::bplapply(
        batches,
        FUN,
        print_progress = print_progress,
        BPPARAM = BPPARAM
    )
}
