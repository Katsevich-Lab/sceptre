#' Import an annotated SingleCellExperiment
#'
#' Use the `counts` assay for responses and the `counts` assay of the
#' `grna` alternative experiment for guides. Both must be in-memory count
#' matrices as in [import_data()]. Row names give response and guide IDs.
#' For mitochondrial QC, sceptre looks for the prefix `MT-` in
#' `rowData(sce)$gene_name`, or in the response IDs if that column is absent.
#'
#' In the guide experiment's `rowData`, supply a `grna_target` for every
#' guide. Use `"non-targeting"` for controls. An optional `vector_id`
#' column groups guides as in [import_data()]. The alternative experiment
#' name `vector` is reserved for the sums over guides on each vector.
#'
#' For [construct_cis_pairs()], supply target coordinates in `target_chr`,
#' `target_start` and `target_end`, or use the `chr`, `start` and `end`
#' convention of [import_data()]. Use one convention only. Leave all three
#' values missing for a guide without coordinates. The guide experiment's
#' `rowRanges` describe guide locations and never supply target coordinates.
#'
#' Cells must be in the same order across assays. Import keeps the screen's
#' column names. If absent, it uses the assays' stored cell IDs or
#' assigns `"cell_1"`, `"cell_2"`, ... in column order if none are available.
#'
#' sceptre treats all columns of `colData(sce)` as `extra_covariates` in
#' [import_data()]. It checks every column at import and considers each
#' one when constructing the default formula. Give each column a unique
#' name. Use numeric, logical, character or factor columns with no missing
#' or infinite values.
#' The names `response_n_nonzero`, `response_n_umis`, `response_p_mito`,
#' `grna_n_nonzero` and `grna_n_umis` are reserved for computed QC metrics.
#'
#' @param sce A [SingleCellExperiment::SingleCellExperiment] with cells in columns.
#' @inheritParams import_data
#' @return A [sceptre_object-class] containing the annotated screen. Import
#'   leaves `sce` unchanged. [get_cell_covariates()] returns the computed
#'   QC metrics followed by all columns of `colData(sce)`.
#' @export
#' @examples
#' guides <- SummarizedExperiment::SummarizedExperiment(
#'   assays = list(counts = rbind(g1 = c(3, 0), g2 = c(0, 4))),
#'   rowData = S4Vectors::DataFrame(grna_target = c("A", "non-targeting"))
#' )
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = rbind(A = c(2, 5), B = c(1, 3))),
#'   colData = S4Vectors::DataFrame(batch = c("a", "b")),
#'   altExps = list(grna = guides)
#' )
#' sceptre_object <- import_data_from_sce(sce, moi = "low")
#' get_cell_covariates(sceptre_object)
import_data_from_sce <- function(sce, moi) {
    if (!methods::is(sce, "SingleCellExperiment")) {
        stop("`sce` must be a SingleCellExperiment.")
    }
    experiments <- SingleCellExperiment::altExpNames(sce)
    if (sum(experiments %in% "grna") != 1L) {
        stop("Supply one alternative experiment named `grna`.")
    }
    if ("vector" %in% experiments) {
        stop(
            "Rename the `vector` alternative experiment. sceptre uses this name for vector sums."
        )
    }
    guides <- SingleCellExperiment::altExp(sce, "grna", withDimnames = FALSE)
    cell_ids <- sce_cell_ids(sce, guides)
    colnames(sce) <- colnames(guides) <- cell_ids

    # For mitochondrial QC, prefer gene symbols to IDs such as Ensembl IDs.
    gene_names <- SummarizedExperiment::rowData(sce)[["gene_name"]]
    if (is.null(gene_names)) {
        gene_names <- rownames(sce)
    } else {
        gene_names <- as.character(gene_names)
        if (length(gene_names) != nrow(sce)) {
            stop("Supply one `gene_name` per response for mitochondrial QC.")
        }
    }

    # A formula refers to each covariate by name. With duplicate names,
    # R would silently use only the first matching column.
    cell_metadata <- SummarizedExperiment::colData(sce)
    if (anyDuplicated(names(cell_metadata))) {
        stop("Give each column of `colData(sce)` a unique name.")
    }

    # Use the same covariate checks, vector sums and QC as matrix import.
    sceptre_object <- import_data(
        response_matrix = sce_counts(sce, "response"),
        grna_matrix = sce_counts(guides, "grna"),
        grna_target_data_frame = sce_targets(guides),
        moi = moi,
        extra_covariates = as.data.frame(cell_metadata, optional = TRUE),
        response_names = gene_names
    )

    # Keep the annotated experiments, replacing only the storage format
    # of the two count matrices so sceptre can read them by row.
    SummarizedExperiment::assay(sce, "counts") <- get_response_matrix(
        sceptre_object
    )
    imported_guides <- SingleCellExperiment::altExp(sceptre_object@data, "grna")
    SummarizedExperiment::assay(guides, "counts") <- get_screen_counts(
        imported_guides
    )
    SingleCellExperiment::altExp(sce, "grna") <- guides
    if (has_vector_counts(sceptre_object@data)) {
        SingleCellExperiment::altExp(sce, "vector") <-
            SingleCellExperiment::altExp(sceptre_object@data, "vector")
    }

    # The screen already contains the extra covariates in colData. Only
    # the computed metrics need to be copied from the matrix import.
    metrics <- SingleCellExperiment::int_colData(sceptre_object@data)$sceptre
    SingleCellExperiment::int_colData(sce)$sceptre <- metrics
    sceptre_object@data <- sce
    sceptre_object
}


# Read one counts assay with its experiment's current feature and cell IDs.
sce_counts <- function(experiment, label) {
    if (sum(SummarizedExperiment::assayNames(experiment) %in% "counts") != 1L) {
        stop("Supply one `counts` assay in the ", label, " experiment.")
    }
    ids <- rownames(experiment)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
        stop("Supply a nonblank ID for each row of the ", label, " experiment.")
    }
    counts <- get_screen_counts(experiment)
    if (methods::is(counts, "odm") || methods::is(counts, "DelayedMatrix")) {
        stop("The ", label, " counts must be in memory.")
    }
    counts
}


# The default assay accessor can hide reversed columns by applying the
# screen's current cell IDs. Check the stored labels before using those IDs.
sce_cell_ids <- function(sce, guides) {
    assays <- c(
        SummarizedExperiment::assays(sce, withDimnames = FALSE),
        SummarizedExperiment::assays(guides, withDimnames = FALSE)
    )
    stored <- lapply(assays, colnames)
    current <- colnames(sce)

    # A whole-screen rename can leave the original barcodes on the guide
    # experiment too. Check those barcodes against the stored assay labels.
    if (!identical(colnames(guides), current)) {
        stored <- c(stored, list(colnames(guides)))
    }
    if (is.null(current)) {
        return(resolve_cell_ids(stored, ncol(sce)))
    }
    if (any(!vapply(stored, is.null, logical(1)))) {
        ids <- resolve_cell_ids(stored, ncol(sce))
        if (!identical(current, ids) && setequal(current, ids)) {
            stop(
                "The screen and its assays list the same cells in different orders."
            )
        }
    }
    resolve_cell_ids(list(current), ncol(sce))
}


# Build the analysis table without treating guide locations as target locations.
sce_targets <- function(guides) {
    annotations <- SummarizedExperiment::rowData(guides)
    target <- as.character(annotations[["grna_target"]])
    if (
        length(target) != nrow(guides) ||
            anyNA(target) ||
            any(!nzchar(trimws(target)))
    ) {
        stop("Supply a nonempty `grna_target` for every guide in `rowData`.")
    }
    targets <- data.frame(grna_id = rownames(guides), grna_target = target)
    if ("vector_id" %in% names(annotations)) {
        targets$vector_id <- as.character(annotations[["vector_id"]])
    }

    # Translate the Hub's target_* fields to import_data()'s column names.
    fields <- c("chr", "start", "end")
    prefixed <- paste0("target_", fields)
    if (any(prefixed %in% names(annotations))) {
        if (any(fields %in% names(annotations))) {
            stop("Supply only one set of target coordinates in guide rowData.")
        }
        fields <- prefixed
    }
    present <- fields %in% names(annotations)
    if (!any(present)) {
        return(targets)
    }
    if (
        !all(present) ||
            anyDuplicated(names(annotations)[names(annotations) %in% fields])
    ) {
        stop(
            "Supply chromosome, start and end together exactly once for target coordinates."
        )
    }
    targets$chr <- as.character(annotations[[fields[1L]]])
    targets$start <- annotations[[fields[2L]]]
    targets$end <- annotations[[fields[3L]]]
    missing <- is.na(targets$chr) + is.na(targets$start) + is.na(targets$end)
    if (any(missing %in% 1:2)) {
        stop("Supply all three target coordinates or none for each guide.")
    }

    # construct_cis_pairs() uses one span per target. Different guides can
    # extend that span, but it cannot cross chromosomes.
    located <- missing == 0L & target != "non-targeting"
    locations <- unique(targets[located, c("grna_target", "chr")])
    if (anyDuplicated(locations$grna_target)) {
        stop("Supply one chromosome per target.")
    }
    targets
}
