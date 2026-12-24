#' Data getter functions
#'
#' The data getter functions (i.e., `get_response_matrix()`,
#' `get_grna_matrix()`, `get_cell_covariates()`) return of a specified data
#' field from a `sceptre_object`.
#'
#' @param sceptre_object a `sceptre_object`
#'
#' @return
#' `get_response_matrix()` returns the response matrix contained within a
#' `sceptre_object`.
#'
#' `get_grna_matrix()` returns the gRNA matrix contained within a
#' `sceptre_object`.
#'
#' `get_cell_covariates()` returns a data frame with the computed cell
#' covariates and the extra covariates selected at import. Other columns
#' in an annotated [SingleCellExperiment::SingleCellExperiment] stay on
#' the screen and do not enter the model.
#'
#' If you supplied `vector_id` at import, `get_grna_matrix()` returns one row
#' per vector, summed over its guides. In `get_cell_covariates()`, `grna_n_umis`
#' gives the total across vectors and `grna_n_nonzero` counts detected vectors.
#'
#' In-memory count matrices use the screen's shared cell IDs as column
#' names. Legacy ondisc matrices retain their stored names.
#' @export
#' @examples
#' # 1. create a sceptre_object
#'
#' data(highmoi_example_data)
#' data(grna_target_data_frame_highmoi)
#' sceptre_object <- import_data(
#'   response_matrix = highmoi_example_data$response_matrix,
#'   grna_matrix = highmoi_example_data$grna_matrix,
#'   grna_target_data_frame = grna_target_data_frame_highmoi,
#'   moi = "high",
#'   extra_covariates = highmoi_example_data$extra_covariates,
#'   response_names = highmoi_example_data$gene_names
#' )
#'
#' # 2. extract data fields from the sceptre_object
#' response_matrix <- get_response_matrix(sceptre_object)
#' grna_matrix <- get_grna_matrix(sceptre_object)
#' cell_covariates <- get_cell_covariates(sceptre_object)
get_response_matrix <- function(sceptre_object) {
    get_screen_counts(get_screen(sceptre_object))
}

#' Get gRNA matrix
#'
#' @rdname get_response_matrix
#' @export
get_grna_matrix <- function(sceptre_object) {
    screen <- get_screen(sceptre_object)
    experiment <- if (has_vector_counts(screen)) "vector" else "grna"
    get_screen_counts(SingleCellExperiment::altExp(screen, experiment))
}

#' Get cell covariates
#'
#' @rdname get_response_matrix
#' @export
get_cell_covariates <- function(sceptre_object) {
    screen <- get_screen(sceptre_object)
    metrics <- SingleCellExperiment::int_colData(screen)[["sceptre"]]
    columns <- if (!is.null(metrics)) S4Vectors::metadata(metrics)$covariate_names
    if (is.null(columns)) {
        stop("Call sceptre::updateObject() to upgrade this screen's cell covariates.")
    }

    # Select only the requested annotations. A user column with the same
    # name as a QC metric must never replace the value sceptre computed.
    extra <- setdiff(columns, names(metrics))
    cells <- SummarizedExperiment::colData(screen)
    covariates <- cbind(metrics, cells[, extra, drop = FALSE])
    rownames(covariates) <- colnames(screen)
    as.data.frame(covariates[, columns, drop = FALSE], optional = TRUE)
}


# Report old layouts consistently at every public screen getter.
get_screen <- function(sceptre_object) {
    check_sceptre_layout(sceptre_object)
    sceptre_object@data
}


# Return counts with the experiment's row and column labels when supported.
get_screen_counts <- function(experiment) {
    # Inspect the stored counts first. Legacy ODMs cannot accept new dimnames.
    counts <- SummarizedExperiment::assay(experiment, "counts", withDimnames = FALSE)
    if (methods::is(counts, "odm")) {
        return(counts)
    }

    SummarizedExperiment::assay(experiment, "counts", withDimnames = TRUE)
}


#' Get gRNA assignments
#'
#' `get_grna_assignments()` returns the gRNA-to-cell assignments contained
#' within a `sceptre_object`. The output is a sparse logical matrix, with gRNAs
#' in the rows and cells in the columns. A given entry of the matrix is set to
#' `TRUE` if the given gRNA is assigned to the given cell (and `FALSE`
#' otherwise).
#'
#' When using the "maximum" assignment strategy, exactly one gRNA is assigned to
#' a given cell. In other words, each column of the gRNA-to-cell assignment
#' matrix contains exactly one TRUE entry.
#'
#' @param sceptre_object a `sceptre_object` that has had `assign_grnas()` called
#' on it
#' @param apply_cellwise_qc a logical value (i.e., `TRUE` or `FALSE`) indicating
#' whether to return the gRNA-to-cell assignment matrix after cellwise QC has
#' been applied (default `FALSE`)
#'
#' @return a sparse logical matrix containing the gRNA-to-cell assignments.
#' If you supplied `vector_id` at import, each row gives one vector's assignments.
#' @export
#' @examples
#' data(highmoi_example_data)
#' data(grna_target_data_frame_highmoi)
#' # import data
#' sceptre_object <- import_data(
#'   response_matrix = highmoi_example_data$response_matrix,
#'   grna_matrix = highmoi_example_data$grna_matrix,
#'   grna_target_data_frame = grna_target_data_frame_highmoi,
#'   moi = "high",
#'   extra_covariates = highmoi_example_data$extra_covariates,
#'   response_names = highmoi_example_data$gene_names
#' )
#' discovery_pairs <- construct_cis_pairs(sceptre_object)
#' sceptre_object <- sceptre_object |>
#'   set_analysis_parameters(
#'     discovery_pairs = discovery_pairs,
#'     side = "left"
#'   ) |>
#'   assign_grnas(method = "mixture") |>
#'   run_qc()
#'
#' grna_assignment_matrix <- get_grna_assignments(
#'   sceptre_object = sceptre_object
#' )
#' grna_assignment_matrix_with_qc <- get_grna_assignments(
#'   sceptre_object = sceptre_object,
#'   apply_cellwise_qc = TRUE
#' )
get_grna_assignments <- function(sceptre_object, apply_cellwise_qc = FALSE) {
    if (!sceptre_object@functs_called[["assign_grnas"]]) {
        stop(
            "`assign_grnas()` has not yet been called on the `sceptre_object`."
        )
    }

    # Each guide's cell indices are sorted and unique. We can build one row
    # per guide without allocating a guide index for every assignment.
    assignments <- sceptre_object@initial_grna_assignment_list
    mat <- methods::new(
        "ngRMatrix",
        # j lists the assigned cells in guide order, numbering cells from zero.
        j = unlist(assignments, use.names = FALSE) - 1L,
        # p marks the boundaries between guides in j. For example, guides
        # with 2, 0 and 3 assigned cells give p = c(0, 2, 2, 5).
        p = c(0L, cumsum(lengths(assignments, use.names = FALSE))),
        Dim = c(length(assignments), ncol(get_grna_matrix(sceptre_object))),
        Dimnames = list(names(assignments), NULL)
    )

    if (apply_cellwise_qc) {
        if (!sceptre_object@functs_called[["run_qc"]]) {
            stop("QC has not yet been called on this sceptre_object.")
        }
        mat <- mat[, sceptre_object@cells_in_use]
    }
    return(mat)
}
