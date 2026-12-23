# Guide annotations stay aligned with the count rows, including unmapped
# guides. A screen without a vector mapping uses individual gRNAs throughout.
guide_vector_ids <- function(sceptre_object) {
    guides <- SingleCellExperiment::altExp(get_screen(sceptre_object), "grna")
    SummarizedExperiment::rowData(guides)[["vector_id"]]
}


assignment_unit <- function(sceptre_object) {
    if (is.null(guide_vector_ids(sceptre_object))) "gRNA" else "vector"
}


# Return one count row per analysis ID. Count plots can run before users
# set parameters, so compute the sums on demand until they are stored.
get_analysis_grna_matrix <- function(sceptre_object) {
    counts <- sceptre_object@import_grna_assignment_info$vector_counts
    if (!is.null(counts)) {
        return(counts)
    }
    guides <- get_grna_matrix(sceptre_object)
    vector_id <- guide_vector_ids(sceptre_object)
    if (is.null(vector_id)) {
        return(guides)
    }

    vector_ids <- sceptre_object@grna_target_data_frame$grna_id
    collapse_grna_matrix(guides, vector_id, vector_ids)
}


# Map guide rows to the order used in the target table, including vectors
# whose guides all have zero counts. Unmapped rows have no vector ID.
collapse_grna_matrix <- function(grna_matrix, vector_id, vector_ids) {
    mapped <- which(!is.na(vector_id))
    index <- match(vector_id[mapped], vector_ids)
    if (methods::is(grna_matrix, "odm")) {
        return(sum_ondisc_guides(grna_matrix, mapped, index, vector_ids))
    }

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


# Prepare the same maximum, UMI fraction and model covariates as an import
# of pre-summed vectors. The screen retains the original guide measurements.
prepare_vector_analysis <- function(sceptre_object) {
    # Reusing the screen with new parameters does not change the counts.
    if (!is.null(sceptre_object@import_grna_assignment_info$vector_counts) ||
        is.null(guide_vector_ids(sceptre_object))) {
        return(sceptre_object)
    }

    counts <- get_analysis_grna_matrix(sceptre_object)
    summary <- compute_cell_covariates(
        counts, character(), compute_p_mito = FALSE, compute_max_feature = TRUE
    )
    sceptre_object@import_grna_assignment_info <- list(
        max_grna = summary$feature_w_max_expression,
        max_grna_frac_umis = summary$frac_umis_max_feature,
        vector_counts = counts,
        vector_n_umis = summary$n_umis,
        vector_n_nonzero = summary$n_nonzero
    )
    sceptre_object
}


# Existing formulas use the gRNA covariate names for the units analyzed.
# Only replace those columns in the copy used for modeling and assignment.
get_analysis_covariates <- function(sceptre_object) {
    covariates <- get_cell_covariates(sceptre_object)
    info <- sceptre_object@import_grna_assignment_info
    if (!is.null(info$vector_counts)) {
        covariates$grna_n_umis <- info$vector_n_umis
        covariates$grna_n_nonzero <- info$vector_n_nonzero
    }
    covariates
}
