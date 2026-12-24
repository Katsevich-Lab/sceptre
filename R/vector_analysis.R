# Validate the guide IDs. Without vector_id, return the original table.
# With vector_id, check the mapping and return one target row per vector.
analysis_targets <- function(grna_target_data_frame) {
    guide_ids <- grna_target_data_frame$grna_id
    repeated <- unique(guide_ids[duplicated(guide_ids)])
    if (length(repeated) > 0L) {
        stop(
            "Each `grna_id` must appear only once in `grna_target_data_frame`. ",
            "Repeated IDs: ", paste(repeated, collapse = ", ")
        )
    }
    if (!"vector_id" %in% names(grna_target_data_frame)) {
        return(grna_target_data_frame)
    }

    vector_ids <- as.character(grna_target_data_frame$vector_id)
    if (anyNA(vector_ids) || any(!nzchar(vector_ids))) {
        stop("Each mapped guide must have a nonempty `vector_id`.")
    }
    check_assignment_ids(vector_ids, "vector")

    # If a guide ID also names a vector, the guide must belong to it.
    shared <- guide_ids %in% vector_ids
    if (any(guide_ids[shared] != vector_ids[shared])) {
        stop("A `vector_id` cannot name a guide on another vector.")
    }
    vector_targets(as.data.frame(grna_target_data_frame))
}


# Build one target row per vector. Ignore guide-specific fields such as
# spacer sequence so two different spacers cannot create duplicate tests.
vector_targets <- function(guides) {
    targets <- dplyr::distinct(guides, vector_id, grna_target)
    if (anyDuplicated(targets$vector_id)) {
        stop("All guides on a vector must share the same target.")
    }

    # Keep each vector's smallest start and largest end. This lets
    # construct_cis_pairs() find the full span of a target even when
    # several vectors target it.
    if ("chr" %in% names(guides)) {
        locations <- dplyr::distinct(guides, vector_id, chr)
        if (anyDuplicated(locations$vector_id)) {
            stop(
                "Supply target coordinates for all guides on a vector on the ",
                "same chromosome, or omit them for the entire vector."
            )
        }
        targets$chr <- locations$chr
    }
    if (all(c("start", "end") %in% names(guides))) {
        index <- match(guides$vector_id, targets$vector_id)
        targets$start <- as.vector(tapply(guides$start, index, min))
        targets$end <- as.vector(tapply(guides$end, index, max))
    }

    # Store vector IDs in grna_id so the assignment code can look up
    # each vector by its row name in get_grna_matrix().
    fields <- intersect(names(guides), names(targets))
    targets |>
        dplyr::select(dplyr::all_of(fields)) |>
        dplyr::rename(grna_id = vector_id)
}


# With vector_id, return the guide annotations and a matrix of UMI sums
# with one row per vector and one column per cell. Otherwise return NULL.
prepare_vectors <- function(grna_matrix, grna_target_data_frame, targets) {
    if (!"vector_id" %in% names(grna_target_data_frame)) {
        return(NULL)
    }
    # Put annotations in the same order as the guide counts. A guide
    # missing from the table keeps its counts and gets an NA vector ID.
    guide_rows <- match(rownames(grna_matrix), grna_target_data_frame$grna_id)
    annotations <- S4Vectors::DataFrame(
        grna_target_data_frame, check.names = FALSE
    )[guide_rows, , drop = FALSE]
    rownames(annotations) <- rownames(grna_matrix)

    counts <- sum_guides_by_vector(
        grna_matrix, annotations$vector_id, as.character(targets$grna_id)
    )
    list(annotations = annotations, counts = counts)
}


# Follow the vector order in the target table, even if the guide matrix
# lists the guides in a different order. Keep rows for all-zero vectors.
sum_guides_by_vector <- function(grna_matrix, guide_to_vector, vector_ids) {
    # Map each guide with a known vector ID to its output row.
    mapped <- which(!is.na(guide_to_vector))
    index <- match(guide_to_vector[mapped], vector_ids)
    if (methods::is(grna_matrix, "odm")) {
        return(sum_ondisc_guides(grna_matrix, mapped, index, vector_ids))
    }

    # A 1 in row v, column g adds guide g's counts to vector v.
    membership <- Matrix::sparseMatrix(
        i = index, j = mapped, x = 1,
        dims = c(length(vector_ids), nrow(grna_matrix)),
        dimnames = list(vector_ids, NULL)
    )
    methods::as(membership %*% grna_matrix, "RsparseMatrix")
}


# Read one guide at a time from disk. Save its nonzero counts and the
# corresponding cell indices to build a sparse matrix of vector sums.
sum_ondisc_guides <- function(grna_matrix, mapped, index, vector_ids) {
    cells <- counts <- vector("list", length(mapped))
    for (k in seq_along(mapped)) {
        row <- grna_matrix[mapped[k], ]
        cells[[k]] <- which(row != 0)
        counts[[k]] <- row[cells[[k]]]
    }
    # Replace each guide's row number with its vector's row number.
    # sparseMatrix adds the counts for each vector and cell.
    Matrix::sparseMatrix(
        i = rep.int(index, lengths(cells)),
        j = unlist(cells, use.names = FALSE),
        x = as.numeric(unlist(counts, use.names = FALSE)),
        dims = c(length(vector_ids), ncol(grna_matrix)),
        dimnames = list(vector_ids, NULL),
        repr = "R"
    )
}


has_vector_counts <- function(screen) {
    "vector" %in% SingleCellExperiment::altExpNames(screen)
}


assignment_unit <- function(sceptre_object) {
    if (has_vector_counts(get_screen(sceptre_object))) "vector" else "gRNA"
}
