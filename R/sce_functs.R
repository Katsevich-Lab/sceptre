#' Import data from a SingleCellExperiment
#'
#' Read response counts from the `counts` assay and guide counts from the
#' `counts` assay of the named alternative experiment. The matrices must use
#' the same cell order. Count matrices use the same in-memory classes as
#' [import_data()], which computes the standard cell covariates.
#'
#' Cell IDs come from `colnames(sce)`. If absent, the importer uses the stored
#' count matrix barcodes, which must agree when both matrices supply them.
#' If neither supplies barcodes, cells receive sequential text IDs.
#' When both matrices store the same unique barcodes in different orders,
#' import stops even if the SCE has been renamed. Otherwise, an SCE with
#' cell names determines the shared cell order. Import never reorders counts.
#'
#' The row names of each experiment must be unique, nonmissing, and nonblank.
#' The guide IDs come from the guide experiment's row names. Supply
#' `grna_target_data_frame` as in [import_data()] or place the guide targets in
#' the `grna_target` column of its `rowData`. Missing targets are excluded from
#' the target table. Optional target coordinates can be supplied there as
#' `target_chr`, `target_start` and `target_end`, or as `chr`, `start` and
#' `end`. Guide coordinates in `rowRanges` describe the guides themselves.
#'
#' @param sce A `SingleCellExperiment`, with responses in rows and cells in
#'   columns.
#' @inheritParams import_data
#' @param grna_target_data_frame An optional guide-to-target data frame. By
#'   default, read the targets from the guide alternative experiment.
#' @param grna_altexp The name of the guide alternative experiment, by default
#'   `"grna"`.
#' @param extra_covariates Names of columns in `colData(sce)` to include as
#'   additional covariates. The default selects no additional columns.
#' @return An initialized `sceptre_object`.
#' @export
#' @examples
#' data(lowmoi_example_data)
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = lowmoi_example_data$response_matrix),
#'   colData = S4Vectors::DataFrame(lowmoi_example_data$extra_covariates)
#' )
#' SingleCellExperiment::altExp(sce, "grna") <-
#'   SummarizedExperiment::SummarizedExperiment(
#'     assays = list(counts = lowmoi_example_data$grna_matrix)
#'   )
#' sceptre_object <- import_data_from_sce(
#'   sce, moi = "low",
#'   grna_target_data_frame = lowmoi_example_data$grna_target_data_frame
#' )
import_data_from_sce <- function(
    sce,
    moi,
    grna_target_data_frame = NULL,
    grna_altexp = "grna",
    extra_covariates = character(),
    response_names = NA_character_
) {
    if (!methods::is(sce, "SingleCellExperiment")) {
        stop("`sce` must be a SingleCellExperiment.")
    }
    if (!is.character(grna_altexp) || length(grna_altexp) != 1L ||
        !grna_altexp %in% SingleCellExperiment::altExpNames(sce)) {
        stop("`grna_altexp` must name a guide alternative experiment of `sce`.")
    }
    guides <- SingleCellExperiment::altExp(sce, grna_altexp)
    if (!"counts" %in% SummarizedExperiment::assayNames(sce) ||
        !"counts" %in% SummarizedExperiment::assayNames(guides)) {
        stop("`sce` and its guide alternative experiment must each have a `counts` assay.")
    }
    check_feature_ids <- function(ids, experiment) {
        if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
            stop("The ", experiment, " experiment must have a nonblank ID for every feature.")
        }
    }
    check_feature_ids(rownames(sce), "response")
    check_feature_ids(rownames(guides), "guide")
    cell_ids <- sce_cell_ids(sce, guides)
    if (is.null(colnames(sce))) {
        colnames(sce) <- colnames(guides) <- cell_ids
    }
    cell_data <- SummarizedExperiment::colData(sce)
    if (!is.character(extra_covariates) || anyDuplicated(extra_covariates) ||
        !all(extra_covariates %in% names(cell_data))) {
        stop("`extra_covariates` must contain unique column names from `colData(sce)`.")
    }
    if (is.null(grna_target_data_frame)) {
        grna_target_data_frame <- grna_targets_from_experiment(guides)
    }
    import_data(
        response_matrix = SummarizedExperiment::assay(sce, "counts"),
        grna_matrix = SummarizedExperiment::assay(guides, "counts"),
        grna_target_data_frame = grna_target_data_frame,
        moi = moi,
        extra_covariates = as.data.frame(
            cell_data[, extra_covariates, drop = FALSE], optional = TRUE
        ),
        response_names = response_names
    )
}


# Check stored barcodes before assay() overlays the current experiment names.
sce_cell_ids <- function(sce, guides) {
    response <- SummarizedExperiment::assay(sce, "counts", withDimnames = FALSE)
    guide <- SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE)
    if (is.null(colnames(sce))) {
        # Resolve IDs before converting unnamed colData to a base data frame.
        return(screen_cell_ids(response, guide, data.frame()))
    }

    response_ids <- colnames(response)
    guide_ids <- colnames(guide)
    if (!is.null(response_ids) && !is.null(guide_ids) &&
        !identical(unname(response_ids), unname(guide_ids)) &&
        !anyDuplicated(response_ids) && !anyDuplicated(guide_ids) &&
        setequal(response_ids, guide_ids)) {
        stop("The response and guide counts store the same cell barcodes in different orders.")
    }
    colnames(sce)
}


# Translate guide feature metadata into the target table expected by import_data().
grna_targets_from_experiment <- function(guides) {
    targets <- as.data.frame(SummarizedExperiment::rowData(guides), optional = TRUE)
    if (!"grna_target" %in% names(targets)) {
        stop("Supply `grna_target_data_frame` or a `grna_target` column in the guide rowData.")
    }
    coordinates <- c(chr = "target_chr", start = "target_start", end = "target_end")
    if (any(coordinates %in% names(targets))) {
        if (any(names(coordinates) %in% names(targets))) {
            stop("Supply one set of target coordinates in the guide rowData.")
        }
        present <- coordinates %in% names(targets)
        names(targets)[match(coordinates[present], names(targets))] <- names(coordinates)[present]
    }
    targets$grna_id <- rownames(guides)
    targets[!is.na(targets$grna_target), , drop = FALSE]
}
