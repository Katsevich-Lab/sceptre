# The alternative experiment used for analysis also determines plot labels.
has_vector_counts <- function(screen) {
    "vector" %in% SingleCellExperiment::altExpNames(screen)
}


assignment_unit <- function(sceptre_object) {
    if (has_vector_counts(get_screen(sceptre_object))) "vector" else "gRNA"
}


# Align the original annotations to the guide rows and sum counts in the
# order of the vector target table. Unannotated guides have no vector ID.
prepare_vectors <- function(grna_matrix, grna_target_data_frame, targets) {
    if (!"vector_id" %in% names(grna_target_data_frame)) {
        return(NULL)
    }
    guide_rows <- match(rownames(grna_matrix), grna_target_data_frame$grna_id)
    annotations <- S4Vectors::DataFrame(
        grna_target_data_frame, check.names = FALSE
    )[guide_rows, , drop = FALSE]
    rownames(annotations) <- rownames(grna_matrix)
    counts <- collapse_grna_matrix(
        grna_matrix, annotations$vector_id, as.character(targets$grna_id)
    )
    list(annotations = annotations, counts = counts)
}


# Map guide rows to the order used in the target table, including vectors
# whose guides all have zero counts. Unmapped rows have no vector ID.
collapse_grna_matrix <- function(grna_matrix, vector_id, vector_ids) {
    mapped <- which(!is.na(vector_id))
    index <- match(vector_id[mapped], vector_ids)
    if (methods::is(grna_matrix, "odm")) {
        return(sum_ondisc_guides(grna_matrix, mapped, index, vector_ids))
    }

    # Each column selects the vector that receives that guide's counts.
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
