# Each row of the analysis table identifies one guide or one vector.
# Check the mapping before either import path writes count files.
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


# Guide-specific annotations such as spacers belong on the original
# guides. Including them here could give one vector several tests.
vector_targets <- function(guides) {
    targets <- dplyr::distinct(guides, vector_id, grna_target)
    if (anyDuplicated(targets$vector_id)) {
        stop("All guides on a vector must share the same target.")
    }

    # construct_cis_pairs() uses the midpoint of the full target span.
    if ("chr" %in% names(guides)) {
        locations <- dplyr::distinct(guides, vector_id, chr)
        if (anyDuplicated(locations$vector_id)) {
            stop("All guides on a vector must have targets on the same chromosome.")
        }
        targets$chr <- locations$chr
    }
    if (all(c("start", "end") %in% names(guides))) {
        index <- match(guides$vector_id, targets$vector_id)
        targets$start <- as.vector(tapply(guides$start, index, min))
        targets$end <- as.vector(tapply(guides$end, index, max))
    }

    # Preserve column order. Downstream code matches grna_id to the
    # rows of get_grna_matrix(), which now represent vectors.
    fields <- intersect(names(guides), names(targets))
    targets |>
        dplyr::select(dplyr::all_of(fields)) |>
        dplyr::rename(grna_id = vector_id)
}


# Keep annotations in guide matrix order and sums in vector target order.
# A guide absent from the table stays on the screen with no vector ID.
prepare_vectors <- function(grna_matrix, grna_target_data_frame, targets) {
    if (!"vector_id" %in% names(grna_target_data_frame)) {
        return(NULL)
    }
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


# Return one row per vector, including vectors with no detected guides.
sum_guides_by_vector <- function(grna_matrix, guide_to_vector, vector_ids) {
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


# ondisc exposes one dense row at a time. Keep only its nonzero entries.
# sparseMatrix adds counts that share a vector and cell.
sum_ondisc_guides <- function(grna_matrix, mapped, index, vector_ids) {
    cells <- counts <- vector("list", length(mapped))
    for (k in seq_along(mapped)) {
        row <- grna_matrix[mapped[k], ]
        cells[[k]] <- which(row != 0)
        counts[[k]] <- row[cells[[k]]]
    }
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
