# Frozen behavior suite: record the cases as JSON reference files.
#
# For every case, runs the case through the harness, records the exported
# sceptre functions it calls (with every argument value, in order, and the
# state of the analysis object each call returns), and writes the inputs, the
# calls and the observation to <reference dir>/<group>/<case>.json, plus
# <reference dir>/manifest.json. The reference dir is the `reference-results/`
# folder of sceptre-hub (https://github.com/Katsevich-Lab/sceptre-hub), the one
# copy of the reference results, which the tests here and pysceptre both read:
# SCEPTRE_REFERENCE_DIR, or by default a sceptre-hub checkout beside this
# repository (../sceptre-hub/reference-results). The format is described in
# that folder's README.md. Each file is read back and compared with the
# in-memory observation, exactly.
#
# Run from the repository root, against the installed sceptre:
#   Rscript tools/consistency/export.R
#
# Sourcing this file defines the functions without running the export (the
# tests use them to record each case afresh and compare it with its file).

reference_format <- "sceptre-reference/2"

# Internal sceptre functions that draw random numbers, counted per call:
# C++ generators with a fixed seed (std::mt19937 or boost::random::mt19937,
# seed 4) and R's generator under withr::with_seed(4).
reference_rng_sources <- c(
    fisher_yates_sampler = "cpp_mt19937",
    hybrid_fisher_iwor_sampler = "cpp_mt19937",
    crt_index_sampler = "cpp_mt19937",
    crt_index_sampler_fast = "cpp_mt19937",
    sample_combinations_v2 = "cpp_mt19937",
    sample_undercover_pairs_v2 = "cpp_mt19937",
    get_random_starting_guesses = "r_with_seed_4"
)

# ---------------------------------------------------------------------------
# Encoding R values as JSON-ready lists
# ---------------------------------------------------------------------------

reference_scalar <- function(x) jsonlite::unbox(x)

# The folder of the JSON reference files: SCEPTRE_REFERENCE_DIR, or the
# reference-results folder of a sceptre-hub checkout beside this repository.
reference_dir <- function(consistency_dir = file.path("tools", "consistency")) {
    dir <- Sys.getenv("SCEPTRE_REFERENCE_DIR")
    if (nzchar(dir)) return(dir)
    file.path(consistency_dir, "..", "..", "..", "sceptre-hub", "reference-results")
}

# The sceptre-hub commit whose reference files this checkout of sceptre must
# reproduce (sceptre-hub-commit next to this file). CI checks out that commit;
# moving it is how a deliberate change of results is accepted.
reference_hub_commit <- function(consistency_dir = file.path("tools", "consistency")) {
    trimws(readLines(file.path(consistency_dir, "sceptre-hub-commit"), n = 1L))
}

reference_is_table <- function(x) {
    is.list(x) &&
        identical(names(x), c("class", "names", "row_names", "columns"))
}

# An atomic vector: list(type, values, names?, levels?, dim?, dimnames?).
# Doubles keep NA, NaN, Inf and -Inf (jsonlite writes them as strings, with
# na = "string"); NA of every other type becomes JSON null.
reference_encode_vector <- function(x) {
    attrs <- attributes(x)
    standard <- c("names", "dim", "dimnames", "levels", "class")
    other <- attrs[setdiff(names(attrs), standard)]
    if (is.factor(x)) {
        out <- list(
            type = reference_scalar("factor"),
            levels = levels(x),
            values = reference_null_na(as.character(x))
        )
        if (!identical(class(x), "factor")) out$class <- class(x)
    } else {
        if (!is.null(attrs[["class"]])) {
            stop("Cannot encode a classed vector: ", attrs[["class"]][[1L]])
        }
        type <- typeof(x)
        if (!type %in% c("double", "integer", "logical", "character")) {
            stop("Cannot encode a vector of type ", type)
        }
        values <- if (type == "double") {
            as.vector(x)
        } else {
            reference_null_na(as.vector(x))
        }
        out <- list(type = reference_scalar(type), values = values)
    }
    if (!is.null(attrs[["names"]])) out$names <- reference_null_na(attrs[["names"]])
    if (!is.null(attrs[["dim"]])) out$dim <- as.integer(attrs[["dim"]])
    if (!is.null(attrs[["dimnames"]])) {
        out$dimnames <- lapply(unname(attrs[["dimnames"]]), reference_null_na)
    }
    # Other attributes, such as the `package` of an S4 class name.
    if (length(other)) out$attributes <- lapply(other, reference_encode)
    out
}

# A vector whose NA elements become JSON null (a list, since jsonlite would
# otherwise write them as "NA").
reference_null_na <- function(x) {
    x <- as.vector(x)
    if (!anyNA(x)) {
        return(x)
    }
    lapply(x, function(e) if (is.na(e)) NULL else reference_scalar(e))
}

reference_encode_table <- function(plain) {
    if (anyDuplicated(plain$names) || any(!nzchar(plain$names))) {
        stop("Cannot encode a table with duplicated or empty column names")
    }
    columns <- lapply(plain$columns, reference_encode)
    names(columns) <- plain$names
    # class and names are plain arrays, or typed vectors when they carry
    # attributes (an S4 class name records its package).
    plain_or_typed <- function(x) {
        if (is.null(attributes(x))) x else reference_encode_vector(x)
    }
    list(
        type = reference_scalar("table"),
        class = plain_or_typed(plain$class),
        names = plain_or_typed(plain$names),
        row_names = reference_encode_vector(plain$row_names),
        columns = columns
    )
}

# A matrix as 0-based sparse triplets. Sparse matrices keep their stored
# entries (including duplicates and explicit zeros); dense matrices keep their
# nonzero and NA entries, in column-major order.
reference_encode_matrix <- function(m) {
    if (methods::is(m, "Matrix")) {
        if (methods::is(m, "CsparseMatrix") || methods::is(m, "RsparseMatrix")) {
            t <- methods::as(m, "TsparseMatrix")
        } else if (methods::is(m, "TsparseMatrix")) {
            t <- m
        } else {
            t <- methods::as(methods::as(m, "generalMatrix"), "TsparseMatrix")
        }
        i <- t@i
        j <- t@j
        x <- if (methods::.hasSlot(t, "x")) t@x else rep(TRUE, length(i))
    } else {
        nz <- which(m != 0 | is.na(m))
        i <- as.integer((nz - 1L) %% nrow(m))
        j <- as.integer((nz - 1L) %/% nrow(m))
        x <- as.vector(m)[nz]
    }
    dn <- dimnames(m)
    list(
        type = reference_scalar("matrix"),
        class = as.character(class(m)),
        dim = as.integer(dim(m)),
        rownames = if (is.null(dn[[1L]])) NULL else dn[[1L]],
        colnames = if (is.null(dn[[2L]])) NULL else dn[[2L]],
        i = as.integer(i),
        j = as.integer(j),
        x = reference_encode_vector(as.vector(x))
    )
}

reference_list_needs_names_field <- function(x) {
    nm <- names(x)
    (is.null(nm) && length(x) == 0L && !is.null(attr(x, "names"))) ||
        (!is.null(nm) &&
            (length(x) == 0L ||
                anyDuplicated(nm) ||
                any(!nzchar(nm)) ||
                "type" %in% nm))
}

# Any value of an observation or an argument. Named lists become JSON objects
# and unnamed lists arrays; every other value is an object with a `type`.
reference_encode <- function(x) {
    if (is.null(x)) {
        return(NULL)
    }
    if (methods::is(x, "sceptre_object")) {
        stop("sceptre_object values are encoded as references")
    }
    if (inherits(x, "formula")) {
        return(list(
            type = reference_scalar("formula"),
            value = reference_scalar(
                paste(deparse(x, width.cutoff = 500L), collapse = " ")
            )
        ))
    }
    if (is.data.frame(x)) {
        return(reference_encode_table(consistency_plain(x)))
    }
    if (methods::is(x, "Matrix")) {
        return(reference_encode_matrix(x))
    }
    if (reference_is_table(x)) {
        return(reference_encode_table(x))
    }
    if (is.list(x)) {
        unexpected <- setdiff(names(attributes(x)), "names")
        if (length(unexpected)) {
            stop(
                "Cannot encode list attributes: ",
                paste(unexpected, collapse = ", ")
            )
        }
        values <- lapply(x, reference_encode)
        if (reference_list_needs_names_field(x)) {
            return(list(
                type = reference_scalar("list"),
                names = names(x),
                values = unname(values)
            ))
        }
        if (is.null(names(x))) {
            return(unname(values))
        }
        return(values)
    }
    if (is.atomic(x)) {
        return(reference_encode_vector(x))
    }
    stop("Cannot encode a value of class ", class(x)[[1L]])
}

# Plain JSON, one field per line and each vector on one line, so that a
# changed value shows in a diff.
reference_write_json <- function(x, path) {
    json <- jsonlite::toJSON(
        x,
        digits = I(17),
        na = "string",
        null = "null",
        auto_unbox = FALSE,
        pretty = TRUE
    )
    if (grepl("[.]gz$", path)) {
        con <- gzfile(path, "w", compression = 9L)
    } else {
        con <- file(path, "w")
    }
    on.exit(close(con))
    writeLines(json, con, useBytes = TRUE)
}

reference_read_json <- function(path) {
    jsonlite::fromJSON(path, simplifyVector = FALSE)
}

# ---------------------------------------------------------------------------
# Decoding (used to check that the files read back to the observation)
# ---------------------------------------------------------------------------

reference_decode_values <- function(values, type) {
    if (type == "double") {
        out <- vapply(
            values,
            function(e) {
                if (is.character(e)) {
                    switch(
                        e,
                        "NA" = NA_real_,
                        "NaN" = NaN,
                        "Inf" = Inf,
                        "-Inf" = -Inf,
                        stop("Unknown double code: ", e)
                    )
                } else {
                    as.double(e)
                }
            },
            numeric(1L)
        )
        return(out)
    }
    na <- switch(
        type,
        integer = NA_integer_,
        logical = NA,
        character = NA_character_,
        stop("Unknown vector type: ", type)
    )
    out <- vapply(values, function(e) if (is.null(e)) na else e, na)
    out
}

reference_decode_vector <- function(x) {
    type <- x[["type"]]
    if (type == "factor") {
        values <- reference_decode_values(x[["values"]], "character")
        out <- factor(
            values,
            levels = reference_decode_values(x[["levels"]], "character")
        )
        if (!is.null(x[["class"]])) class(out) <- unlist(x[["class"]])
    } else {
        out <- reference_decode_values(x[["values"]], type)
    }
    if (!is.null(x[["dim"]])) dim(out) <- as.integer(unlist(x[["dim"]]))
    if (!is.null(x[["dimnames"]])) {
        attr(out, "dimnames") <- lapply(x[["dimnames"]], function(d) {
            if (is.null(d)) NULL else reference_decode_values(d, "character")
        })
    }
    if (!is.null(x[["names"]])) {
        names(out) <- reference_decode_values(x[["names"]], "character")
    }
    for (a in names(x[["attributes"]])) {
        attr(out, a) <- reference_decode(x[["attributes"]][[a]])
    }
    out
}

reference_vector_types <- c("double", "integer", "logical", "character", "factor")

# Inverse of reference_encode() for observations: tables come back in
# consistency_plain() form, as the harness observes them.
reference_decode <- function(x) {
    if (is.null(x)) {
        return(NULL)
    }
    if (is.list(x) && !is.null(names(x)) && is.character(x[["type"]])) {
        type <- x[["type"]]
        if (type %in% reference_vector_types) {
            return(reference_decode_vector(x))
        }
        if (type == "table") {
            columns <- lapply(x[["columns"]], reference_decode)
            plain_or_typed <- function(v) {
                if (is.list(v) && !is.null(names(v))) {
                    reference_decode_vector(v)
                } else {
                    reference_decode_values(v, "character")
                }
            }
            return(list(
                class = plain_or_typed(x[["class"]]),
                names = plain_or_typed(x[["names"]]),
                row_names = reference_decode_vector(x[["row_names"]]),
                columns = columns
            ))
        }
        if (type == "list") {
            out <- lapply(x[["values"]], reference_decode)
            names(out) <- reference_decode_values(x[["names"]], "character")
            return(out)
        }
        if (type == "formula") {
            return(x[["value"]])
        }
        stop("Cannot decode a value of type ", type)
    }
    lapply(x, reference_decode)
}

# ---------------------------------------------------------------------------
# Recording the exported calls of a case
# ---------------------------------------------------------------------------

reference_recorder <- new.env(parent = emptyenv())

reference_recorder_reset <- function(extdata_dir, saved_object = NULL) {
    r <- reference_recorder
    r$active <- TRUE
    r$depth <- 0L
    r$calls <- list()
    r$getters <- character()
    r$inputs <- list()
    r$input_md5 <- character()
    r$objects <- list()
    r$object_address <- list()
    r$current <- NA_integer_
    r$states <- list()
    r$extdata_dir <- extdata_dir
    r$saved_object <- saved_object
    r$unresolved_objects <- 0L
}

# Paths into the installed package or the session's temporary directory are
# written relative to the repository, or with the random part removed, so
# the files do not depend on the machine.
reference_portable_path <- function(x) {
    r <- reference_recorder
    prefixes <- function(dir) {
        unique(paste0(
            c(dir, normalizePath(dir, mustWork = FALSE)),
            "/"
        ))
    }
    strip <- function(p, dirs) {
        for (d in dirs) {
            if (startsWith(p, d)) {
                return(sub("^/+", "", substring(p, nchar(d) + 1L)))
            }
        }
        NULL
    }
    out <- x
    for (k in seq_along(x)) {
        if (is.na(x[[k]])) next
        if (!is.null(rest <- strip(x[[k]], prefixes(r$extdata_dir)))) {
            out[[k]] <- paste0("inst/extdata/", rest)
        } else if (!is.null(rest <- strip(x[[k]], prefixes(tempdir())))) {
            out[[k]] <- paste0("<tempdir>/", sub("[0-9a-f]+$", "<random>", rest))
        }
    }
    out
}

reference_clear_fits <- function(object) {
    object@response_precomputations <- list()
    object
}

# Where a sceptre_object argument came from: the result of an earlier call
# (the same object in memory, or an identical one), that result with its
# cached fits cleared by hand, or the saved object. Results are kept in memory
# while the case runs, so their addresses are not reused.
reference_object_ref <- function(object) {
    r <- reference_recorder
    ref <- function(k, ...) {
        list(
            type = reference_scalar("sceptre_object"),
            from_call = reference_scalar(k),
            ...
        )
    }
    address <- data.table::address(object)
    calls <- rev(seq_along(r$objects))
    for (k in calls) {
        if (identical(r$object_address[[k]], address)) return(ref(k))
    }
    for (k in calls) {
        if (identical(r$objects[[k]], object)) return(ref(k))
    }
    if (length(object@response_precomputations) == 0L) {
        cleared <- reference_clear_fits(object)
        for (k in calls) {
            if (
                !is.null(r$objects[[k]]) &&
                    identical(reference_clear_fits(r$objects[[k]]), cleared)
            ) {
                return(ref(
                    k,
                    modified = reference_scalar("response_precomputations cleared")
                ))
            }
        }
    }
    if (!is.null(r$saved_object) && isTRUE(all.equal(object, r$saved_object))) {
        return(list(
            type = reference_scalar("sceptre_object"),
            source = reference_scalar("saved_object")
        ))
    }
    r$unresolved_objects <- r$unresolved_objects + 1L
    list(
        type = reference_scalar("sceptre_object"),
        source = reference_scalar("unknown")
    )
}

# Matrices and tables passed as arguments are stored once under `inputs` and
# referred to by name.
reference_input_ref <- function(value, key) {
    r <- reference_recorder
    md5 <- consistency_md5(value)
    found <- names(r$input_md5)[r$input_md5 == md5]
    if (length(found)) {
        name <- found[[1L]]
    } else {
        name <- key
        n <- 1L
        while (name %in% names(r$inputs)) {
            n <- n + 1L
            name <- paste0(key, ".", n)
        }
        r$inputs[[name]] <- if (is.matrix(value) || methods::is(value, "Matrix")) {
            reference_encode_matrix(value)
        } else {
            reference_encode(value)
        }
        r$input_md5[[name]] <- md5
    }
    list(type = reference_scalar("input"), name = reference_scalar(name))
}

reference_encode_argument <- function(value, key) {
    if (methods::is(value, "sceptre_object")) {
        return(reference_object_ref(value))
    }
    if (is.data.frame(value) || is.matrix(value) || methods::is(value, "Matrix")) {
        return(reference_input_ref(value, key))
    }
    if (is.character(value)) {
        value <- reference_portable_path(value)
    }
    reference_encode(value)
}

reference_encode_result <- function(value, k) {
    if (methods::is(value, "sceptre_object")) {
        reference_recorder$objects[k] <- list(value)
        reference_recorder$object_address[k] <- list(data.table::address(value))
        return(list(
            type = reference_scalar("sceptre_object"),
            call = reference_scalar(k)
        ))
    }
    reference_encode(value)
}

# Argument values by formal name, in the order they were passed.
reference_match_arguments <- function(original, args) {
    if (!length(args)) {
        return(list())
    }
    placeholders <- lapply(seq_along(args), function(k) {
        as.name(paste0(".reference_arg_", k))
    })
    names(placeholders) <- names(args)
    matched <- as.list(match.call(
        original,
        as.call(c(list(as.name("f")), placeholders))
    ))[-1L]
    index <- as.integer(sub(
        ".reference_arg_",
        "",
        vapply(matched, as.character, "")
    ))
    out <- args[sort(index)]
    names(out) <- names(matched)[order(index)]
    out
}

# The call whose result a call received as its analysis object, unchanged, or
# NA (the saved object, or an object the case changed by hand).
reference_input_call <- function(encoded_args) {
    for (a in encoded_args) {
        if (
            is.list(a) && identical(as.character(a$type), "sceptre_object") &&
                !is.null(a$from_call) && is.null(a$modified)
        ) {
            return(as.integer(a$from_call))
        }
    }
    NA_integer_
}

# A call's state_after: the parts of the state (each element of `tables`,
# `internal` and `import`) that differ from the state after the call its input
# object came from, the parts of `tables` and `internal` it no longer has
# (`removed`), and that call's index (`changes_from`). With no such call, the
# whole state, and changes_from null. `import` is recorded after imports only.
reference_state_change <- function(state, from) {
    base <- if (!is.na(from)) reference_recorder$states[[from]]
    out <- list(changes_from = if (is.na(from)) NULL else reference_scalar(from))
    removed <- character()
    for (part in c("tables", "internal", "import")) {
        now <- state[[part]]
        before <- base[[part]]
        changed <- now[!vapply(names(now), function(n) {
            !is.null(before) && n %in% names(before) && identical(now[[n]], before[[n]])
        }, TRUE)]
        gone <- if (part != "import") setdiff(names(before), names(now))
        if (length(gone)) removed <- c(removed, paste0(part, ".", gone))
        if (length(changed)) out[[part]] <- reference_encode(changed)
    }
    out$removed <- removed
    out
}

reference_wrap_exported <- function(name, original) {
    force(name)
    force(original)
    function(...) {
        r <- reference_recorder
        if (!isTRUE(r$active) || r$depth > 0L) {
            return(original(...))
        }
        # Arguments are forced first: they may themselves call exported
        # functions, which belong to the case's sequence of calls.
        args <- list(...)
        r$depth <- r$depth + 1L
        on.exit(r$depth <- r$depth - 1L, add = TRUE)
        if (startsWith(name, "get_")) {
            r$getters <- union(r$getters, name)
            return(original(...))
        }
        args <- reference_match_arguments(original, args)
        k <- length(r$calls) + 1L
        encoded <- lapply(names(args), function(arg) {
            reference_encode_argument(args[[arg]], paste0(name, ".", arg))
        })
        names(encoded) <- names(args)
        r$calls[[k]] <- list(
            index = reference_scalar(k),
            `function` = reference_scalar(name),
            args = if (length(encoded)) encoded else structure(list(), names = character()),
            defaults_used = setdiff(names(formals(original)), c(names(args), "...")),
            warnings = character(),
            error = NULL,
            result = NULL,
            rng = list(sources = structure(list(), names = character()))
        )
        r$current <- k
        seed_before <- get0(".Random.seed", globalenv())
        on.exit(
            {
                r$calls[[k]]$rng$r_state_changed <- reference_scalar(
                    !identical(seed_before, get0(".Random.seed", globalenv()))
                )
            },
            add = TRUE
        )
        value <- withCallingHandlers(
            original(...),
            warning = function(w) {
                r$calls[[k]]$warnings <- c(
                    r$calls[[k]]$warnings,
                    conditionMessage(w)
                )
            },
            error = function(e) {
                r$calls[[k]]$error <- reference_scalar(conditionMessage(e))
            }
        )
        r$calls[[k]]["result"] <- list(reference_encode_result(value, k))
        # What the returned analysis object holds, so that each call can be
        # checked on its own: given its input object (the state after the call
        # it came from) and its arguments, the same state after it. The
        # getters asked here are not part of the case's calls (depth > 0).
        if (methods::is(value, "sceptre_object")) {
            state <- consistency_state(value, imported = startsWith(name, "import_"))
            r$states[k] <- list(state)
            r$calls[[k]]["state_after"] <- list(reference_state_change(
                state, reference_input_call(encoded)
            ))
        }
        value
    }
}

reference_wrap_rng_source <- function(name, original) {
    force(name)
    force(original)
    function(...) {
        r <- reference_recorder
        k <- r$current
        if (isTRUE(r$active) && !is.na(k)) {
            n <- r$calls[[k]]$rng$sources[[name]]
            r$calls[[k]]$rng$sources[[name]] <- reference_scalar(
                if (is.null(n)) 1L else as.integer(n) + 1L
            )
        }
        original(...)
    }
}

reference_replace_binding <- function(ns, name, value) {
    locked <- bindingIsLocked(name, ns)
    if (locked) unlockBinding(name, ns)
    assign(name, value, envir = ns)
    if (locked) lockBinding(name, ns)
}

# Wrap sceptre's exported functions and random-number sources in place.
# Returns a function that restores the originals.
reference_instrument <- function() {
    ns <- asNamespace("sceptre")
    exported <- sort(getNamespaceExports(ns))
    exported <- exported[vapply(
        exported,
        function(x) {
            f <- get0(x, envir = ns, inherits = FALSE)
            is.function(f) && !methods::is(f, "genericFunction")
        },
        TRUE
    )]
    originals <- list()
    for (name in exported) {
        originals[[name]] <- get(name, envir = ns)
        reference_replace_binding(
            ns,
            name,
            reference_wrap_exported(name, originals[[name]])
        )
    }
    for (name in names(reference_rng_sources)) {
        originals[[name]] <- get(name, envir = ns)
        reference_replace_binding(
            ns,
            name,
            reference_wrap_rng_source(name, originals[[name]])
        )
    }
    function() {
        for (name in names(originals)) {
            reference_replace_binding(ns, name, originals[[name]])
        }
    }
}

# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

reference_saved_object_slots <- function(path) {
    object <- readRDS(path)
    slots <- methods::slotNames(object)
    out <- list()
    for (name in slots) {
        out[[name]] <- tryCatch(
            reference_encode(consistency_plain(methods::slot(object, name))),
            error = function(e) {
                list(
                    type = reference_scalar("unencoded"),
                    reason = reference_scalar(conditionMessage(e))
                )
            }
        )
    }
    out
}

reference_case_rng <- function(calls, observation) {
    sources <- unique(unlist(lapply(calls, function(call) {
        names(call$rng$sources)
    })))
    kinds <- unique(unname(reference_rng_sources[sources]))
    initial <- withr::with_seed(consistency_case_seed, {
        get(".Random.seed", envir = globalenv())
    })
    list(
        uses_random_draws = reference_scalar(length(sources) > 0L),
        uses_cpp_mt19937 = reference_scalar("cpp_mt19937" %in% kinds),
        uses_r_with_seed_4 = reference_scalar("r_with_seed_4" %in% kinds),
        r_state_changed = reference_scalar(
            !identical(observation$rng_after, initial)
        ),
        sources = if (length(sources)) sort(sources) else character()
    )
}

# Output of a git command, or NULL when it fails (exit status other than 0).
reference_git <- function(...) {
    out <- suppressWarnings(tryCatch(
        system2("git", c(...), stdout = TRUE, stderr = FALSE),
        error = function(e) structure(character(), status = 1L)
    ))
    if (is.null(attr(out, "status"))) out else NULL
}

# The commit whose package code was installed: the merge base with
# origin/main when the package sources equal it, otherwise HEAD.
reference_commit <- function() {
    head <- reference_git("rev-parse", "HEAD")
    base <- reference_git("merge-base", "HEAD", "origin/main")
    package_paths <- c("R", "src", "DESCRIPTION", "NAMESPACE", "inst", "data")
    if (length(base)) {
        same <- !is.null(reference_git(
            "diff",
            "--quiet",
            base,
            "HEAD",
            "--",
            package_paths
        ))
        if (same) {
            return(base)
        }
    }
    head
}

# Differences between two cases as read from their JSON files, as readable
# paths. A double vector agrees when its NA, NaN and Inf positions match and
# every other element is within `tolerance` of the expected one, relative to it
# (an expected exact zero allows 1e-12, unless the tolerance is 0): the rule of
# consistency_differences(). Everything else must be identical.
reference_differences <- function(actual, expected, tolerance, path = "case") {
    is_double <- function(x) is.list(x) && identical(x$type, "double")
    if (is_double(expected) && is_double(actual)) {
        others <- setdiff(union(names(actual), names(expected)), "values")
        return(c(
            character(),
            unlist(lapply(others, function(n) {
                reference_differences(
                    actual[[n]], expected[[n]], tolerance, paste0(path, "$", n)
                )
            })),
            reference_double_differences(
                actual$values, expected$values, tolerance, paste0(path, "$values")
            )
        ))
    }
    if (is.list(expected) && is.list(actual)) {
        if (!identical(names(actual), names(expected))) {
            return(paste0(path, ": names differ"))
        }
        if (length(actual) != length(expected)) {
            return(paste0(path, ": length differs"))
        }
        keys <- if (is.null(names(expected))) {
            paste0("[[", seq_along(expected), "]]")
        } else {
            paste0("$", names(expected))
        }
        return(as.character(unlist(lapply(seq_along(expected), function(k) {
            reference_differences(
                actual[[k]], expected[[k]], tolerance, paste0(path, keys[[k]])
            )
        }))))
    }
    if (identical(actual, expected)) character() else paste0(path, ": value differs")
}

reference_double_differences <- function(actual, expected, tolerance, path) {
    if (length(actual) != length(expected)) {
        return(paste0(path, ": length differs"))
    }
    special <- function(v) {
        vapply(v, function(e) if (is.character(e)) e else "finite", "")
    }
    if (!identical(special(actual), special(expected))) {
        return(paste0(path, ": NA/NaN/Inf pattern differs"))
    }
    finite <- special(expected) == "finite"
    a <- as.numeric(unlist(actual[finite]))
    e <- as.numeric(unlist(expected[finite]))
    gap <- abs(a - e)
    allowed <- ifelse(e == 0 & tolerance > 0, 1e-12, tolerance * abs(e))
    bad <- gap > allowed
    if (any(bad)) {
        worst <- which.max(gap / allowed)
        return(sprintf(
            "%s: %d value(s) differ (worst: actual %.17g, expected %.17g)",
            path, sum(bad), a[worst], e[worst]
        ))
    }
    character()
}

# Fields that say which sceptre wrote a file, not what it does.
reference_provenance <- c("format", "sceptre_version", "sceptre_commit")

# Differences between a case recorded afresh and its reference file, both as
# read from JSON. `part` "public" compares everything but the internal state
# (every element named `internal`); "internal" compares the internal state.
reference_compare_case <- function(actual, expected, tolerance, part) {
    actual <- actual[setdiff(names(actual), reference_provenance)]
    expected <- expected[setdiff(names(expected), reference_provenance)]
    if (identical(part, "public")) {
        return(reference_differences(
            consistency_public(actual), consistency_public(expected), tolerance
        ))
    }
    reference_differences(
        consistency_internal(actual), consistency_internal(expected), tolerance
    )
}

# The inputs the cases read from the package and the test folder, by digest:
# a changed input then shows as such, not as changed behavior.
reference_extdata_files <- c(
    "highmoi_example/gem_group_1/barcodes.tsv.gz",
    "highmoi_example/gem_group_1/features.tsv.gz",
    "highmoi_example/gem_group_1/matrix.mtx.gz",
    "highmoi_example/gem_group_2/barcodes.tsv.gz",
    "highmoi_example/gem_group_2/features.tsv.gz",
    "highmoi_example/gem_group_2/matrix.mtx.gz",
    "parse_example/all_genes.csv",
    "parse_example/all_grnas.csv",
    "parse_example/gene_mat.mtx",
    "parse_example/grna_mat.mtx"
)

reference_input_digests <- function(input_dir) {
    list(
        synthetic = lapply(consistency_synthetic_inputs(), consistency_md5),
        example_data = lapply(consistency_example_data(), consistency_md5),
        extdata = as.list(stats::setNames(
            unname(tools::md5sum(vapply(
                reference_extdata_files, consistency_extdata, ""
            ))),
            reference_extdata_files
        )),
        saved_object = unname(tools::md5sum(file.path(
            input_dir, "saved-objects", consistency_saved_object_file
        )))
    )
}

# Run one case with the exported functions instrumented and return the case,
# ready to write, and its manifest entry.
reference_record_case <- function(name, cases, input_dir, meta) {
    spec <- cases[[name]]
    saved_path <- file.path(input_dir, "saved-objects", consistency_saved_object_file)
    is_saved <- identical(name, "saved_object_0_99_0")
    reference_recorder_reset(
        extdata_dir = system.file("extdata", package = "sceptre"),
        saved_object = if (is_saved) {
            readRDS(saved_path)
        }
    )
    # The api case reads the exported functions' formals, which the wrappers
    # would hide; it calls none of them.
    restore <- if (identical(name, "api")) function() NULL else reference_instrument()
    observation <- tryCatch(
        consistency_run_case(name, input_dir),
        finally = {
            reference_recorder$active <- FALSE
            restore()
        }
    )
    r <- reference_recorder
    if (r$unresolved_objects > 0L) {
        stop(name, ": a sceptre_object argument of unknown origin")
    }
    public <- consistency_public(observation)
    internal <- consistency_internal(observation)
    inputs <- r$inputs
    notes <- character()
    if (is_saved) {
        inputs$saved_object <- reference_saved_object_slots(saved_path)
        notes <- c(
            notes,
            paste0(
                "The case starts from an object saved by sceptre 0.99.0 ",
                "(tests/inputs/saved-objects/", consistency_saved_object_file,
                "), an R file Python cannot read. inputs.saved_object ",
                "holds its slots instead."
            )
        )
    }
    modified <- vapply(r$calls, function(call) {
        any(vapply(call$args, function(a) !is.null(a$modified), TRUE))
    }, TRUE)
    if (any(modified)) {
        notes <- c(
            notes,
            paste(
                "Some calls receive an object whose cached response fits",
                "(slot response_precomputations) the case cleared by hand;",
                "their argument says `modified`."
            )
        )
    }
    calls <- r$calls
    case <- list(
        format = reference_scalar(reference_format),
        case = reference_scalar(name),
        group = reference_scalar(spec$group),
        description = reference_scalar(spec$description),
        sceptre_version = reference_scalar(meta$sceptre_version),
        sceptre_commit = reference_scalar(meta$sceptre_commit),
        seed = list(
            kind = RNGkind(),
            seed = reference_scalar(consistency_case_seed)
        ),
        rng = reference_case_rng(calls, observation),
        inputs = if (length(inputs)) inputs else structure(list(), names = character()),
        calls = calls,
        getters_called = sort(r$getters),
        observation = reference_encode(public),
        internal = reference_encode(internal),
        notes = notes
    )
    file <- file.path(spec$group, paste0(name, ".json"))
    entry <- list(
        case = reference_scalar(name),
        group = reference_scalar(spec$group),
        description = reference_scalar(spec$description),
        file = reference_scalar(file),
        functions_called = unique(vapply(calls, function(c) c[["function"]], "")),
        getters_called = sort(r$getters),
        error = if (is.null(public$error)) NULL else reference_scalar(public$error),
        rng = case$rng
    )
    list(case = case, entry = entry, public = public, internal = internal)
}

# Write a recorded case under `out_dir` and read it back: it must give the
# observation exactly. Returns the case as read back.
reference_write_case <- function(recorded, out_dir) {
    path <- file.path(out_dir, recorded$entry$file)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    reference_write_json(recorded$case, path)
    back <- reference_read_json(path)
    name <- recorded$entry$case
    exact <- c(
        consistency_differences(
            reference_decode(back$observation),
            recorded$public,
            0,
            paste0(name, "$observation")
        ),
        consistency_differences(
            {
                d <- reference_decode(back$internal)
                if (is.null(d)) list() else d
            },
            recorded$internal,
            0,
            paste0(name, "$internal")
        )
    )
    if (length(exact)) {
        stop("Read-back differs from the observation:\n", paste(exact, collapse = "\n"))
    }
    back
}

# Where the installed sceptre came from, for the files' provenance fields.
reference_meta <- function() {
    installed <- as.character(utils::packageVersion("sceptre"))
    if (file.exists("DESCRIPTION")) {
        source_version <- unname(read.dcf("DESCRIPTION", "Version")[1L, 1L])
        if (!identical(installed, source_version)) {
            stop(
                "The installed sceptre (", installed, ") is not the one in ",
                "this checkout (", source_version, "). Install it first."
            )
        }
    }
    list(sceptre_version = installed, sceptre_commit = reference_commit())
}

reference_export <- function(
    consistency_dir = file.path("tools", "consistency"),
    cases_to_export = NULL
) {
    input_dir <- file.path(consistency_dir, "tests", "inputs")
    out_dir <- reference_dir(consistency_dir)
    if (!dir.exists(out_dir)) {
        stop("No reference folder at ", out_dir, ": check out sceptre-hub beside ",
            "this repository or set SCEPTRE_REFERENCE_DIR.", call. = FALSE)
    }
    cases <- consistency_cases()
    names_to_export <- names(cases)
    if (!is.null(cases_to_export)) {
        names_to_export <- intersect(names_to_export, cases_to_export)
    }
    meta <- reference_meta()
    entries <- list()
    for (name in names_to_export) {
        message("Recording ", name)
        recorded <- reference_record_case(name, cases, input_dir, meta)
        reference_write_case(recorded, out_dir)
        entries[[name]] <- recorded$entry
    }
    if (is.null(cases_to_export)) {
        manifest <- list(
            format = reference_scalar(reference_format),
            sceptre_version = reference_scalar(meta$sceptre_version),
            sceptre_commit = reference_scalar(meta$sceptre_commit),
            r_version = reference_scalar(R.version$version.string),
            platform = reference_scalar(R.version$platform),
            jsonlite_version = reference_scalar(
                as.character(utils::packageVersion("jsonlite"))
            ),
            seed = list(
                kind = RNGkind(),
                seed = reference_scalar(consistency_case_seed)
            ),
            inputs = reference_input_digests(input_dir),
            cases = unname(entries)
        )
        reference_write_json(manifest, file.path(out_dir, "manifest.json"))
    }
    invisible(entries)
}

if (sys.nframe() == 0L) {
    local({
        script <- sub(
            "^--file=",
            "",
            grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]
        )
        consistency_dir <- dirname(normalizePath(script))
        # Attached as testthat attaches it, so that print() dispatches to the
        # sceptre_object method in the printed summaries.
        suppressPackageStartupMessages(library(sceptre))
        source(file.path(consistency_dir, "harness.R"))
        args <- commandArgs(TRUE)
        reference_export(
            consistency_dir,
            cases_to_export = if (length(args)) args else NULL
        )
    })
}
