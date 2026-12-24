#' Import an annotated SingleCellExperiment
#'
#' Use the `counts` assay for responses and the `counts` assay of the
#' `grna` alternative experiment for guides. Both must be in-memory count
#' matrices as in [import_data()]. Row names give response and guide IDs.
#' If a count matrix stores row names, they must match the corresponding
#' experiment's row names in order. Use unique names for the columns of
#' `rowData` that sceptre reads.
#' For mitochondrial QC, sceptre looks for the prefix `MT-` in
#' `rowData(sce)$gene_name`, or in the response IDs if that column is absent.
#' Supply gene symbols in `gene_name` if the IDs are Ensembl IDs. If no
#' names match, sceptre skips mitochondrial QC.
#'
#' In the guide experiment's `rowData`, supply a `grna_target` for every
#' guide. Use `"non-targeting"` for controls. An optional `vector_id`
#' column groups guides as in [import_data()]. The alternative experiment
#' name `vector` is reserved for the sums over guides on each vector.
#'
#' For [construct_cis_pairs()], supply target coordinates in `target_chr`,
#' `target_start` and `target_end`, or use the `chr`, `start` and `end`
#' convention of [import_data()]. Use one convention only. Supply numeric,
#' 1-based, inclusive positions. Leave all three values missing for a guide
#' without coordinates. For a vector, supply coordinates for all its guides
#' on the same chromosome or omit them for all its guides. The guide experiment's
#' `rowRanges` describe guide locations and never supply target coordinates.
#'
#' Keep cells in the same order in the response and guide experiments.
#' Import uses the screen's column names. After a whole-screen rename,
#' one experiment may still use the original barcodes if the old and new
#' names have no IDs in common. Within each experiment, all stored cell
#' labels must agree. Import never reorders cells.
#' If the screen has no column names, sceptre uses the stored cell IDs or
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
    responses <- SummarizedExperiment::rowData(sce)
    gene_names <- sce_annotation(responses, "gene_name")
    if (is.null(gene_names)) {
        gene_names <- rownames(sce)
    } else {
        gene_names <- as.character(gene_names)
    }

    # A formula refers to each covariate by name. With duplicate names,
    # R would silently use only the first matching column.
    cell_metadata <- SummarizedExperiment::colData(sce)
    if (anyDuplicated(names(cell_metadata))) {
        stop("Give each column of `colData(sce)` a unique name.")
    }

    # Use the same covariate checks, vector sums and QC as matrix import.
    import_data_memory(
        response_matrix = sce_counts(sce, "response"),
        grna_matrix = sce_counts(guides, "grna"),
        grna_target_data_frame = sce_targets(guides),
        moi = moi,
        extra_covariates = as.data.frame(cell_metadata, optional = TRUE),
        response_names = gene_names,
        screen = sce
    )
}


# Read one value per feature. A name lookup alone would silently use the
# first of two columns with the same name.
sce_annotation <- function(annotations, field) {
    if (sum(names(annotations) %in% field) > 1L) {
        stop("Repeated column in rowData: ", field)
    }
    values <- annotations[[field]]
    if (is.null(values)) {
        return(NULL)
    }
    if (methods::is(values, "Rle")) {
        values <- as.vector(values)
    }
    if (
        !is.atomic(values) ||
            !is.null(dim(values)) ||
            length(values) != nrow(annotations)
    ) {
        stop("Supply one `", field, "` value per row.")
    }
    values
}


# Check the stored row IDs before the assay accessor replaces them with
# the experiment's IDs. Otherwise a guide can get another guide's counts.
sce_counts <- function(experiment, label) {
    if (sum(SummarizedExperiment::assayNames(experiment) %in% "counts") != 1L) {
        stop("Supply one `counts` assay in the ", label, " experiment.")
    }
    ids <- rownames(experiment)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
        stop("Supply a nonblank ID for each row of the ", label, " experiment.")
    }
    counts <- SummarizedExperiment::assay(
        experiment,
        "counts",
        withDimnames = FALSE
    )
    if (!is.null(rownames(counts)) && !identical(rownames(counts), ids)) {
        stop("Check the order of the row IDs in the ", label, " counts.")
    }
    if (methods::is(counts, "odm") || methods::is(counts, "DelayedMatrix")) {
        stop("The ", label, " counts must be in memory.")
    }
    SummarizedExperiment::assay(experiment, "counts")
}


# The default assay accessor can hide reversed columns by applying the
# screen's current cell IDs. Check the stored labels before using those IDs.
sce_cell_ids <- function(sce, guides) {
    stored_ids <- function(experiment) {
        assays <- SummarizedExperiment::assays(experiment, withDimnames = FALSE)
        labels <- Filter(Negate(is.null), lapply(assays, colnames))
        if (length(labels)) resolve_cell_ids(labels, ncol(experiment))
    }
    current <- colnames(sce)
    sources <- list(stored_ids(sce), stored_ids(guides), colnames(guides))
    if (is.null(current)) {
        return(resolve_cell_ids(sources, ncol(sce)))
    }

    # After a rename, adding an assay updates the stored barcodes in only
    # that experiment. Any older labels must agree with each other and
    # share no IDs with the new labels, or a cell swap could go unnoticed.
    previous <- Filter(
        function(ids) !is.null(ids) && !identical(ids, current),
        sources
    )
    if (length(previous)) {
        original <- resolve_cell_ids(previous, ncol(sce))
        if (any(original %in% current)) {
            stop(
                "Overlapping cell IDs must be identical and in the same order."
            )
        }
    }
    resolve_cell_ids(list(current), ncol(sce))
}


# Build the analysis table without treating guide locations as target locations.
sce_targets <- function(guides) {
    annotations <- SummarizedExperiment::rowData(guides)
    target <- as.character(sce_annotation(annotations, "grna_target"))
    if (
        length(target) != nrow(guides) ||
            anyNA(target) ||
            any(!nzchar(trimws(target)))
    ) {
        stop("Supply a nonempty `grna_target` for every guide in `rowData`.")
    }
    targets <- data.frame(grna_id = rownames(guides), grna_target = target)
    vector_id <- sce_annotation(annotations, "vector_id")
    if (!is.null(vector_id)) {
        targets$vector_id <- as.character(vector_id)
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
    if (!all(present)) {
        stop(
            "Supply chromosome, start and end together for target coordinates."
        )
    }
    targets$chr <- as.character(sce_annotation(annotations, fields[1L]))
    targets$start <- sce_positions(sce_annotation(annotations, fields[2L]))
    targets$end <- sce_positions(sce_annotation(annotations, fields[3L]))
    missing <- is.na(targets$chr) + is.na(targets$start) + is.na(targets$end)
    if (any(missing %in% 1:2)) {
        stop("Supply all three target coordinates or none for each guide.")
    }
    if (any(!nzchar(trimws(targets$chr), keepNA = TRUE), na.rm = TRUE)) {
        stop("Supply a nonblank target chromosome.")
    }
    if (any(targets$end < targets$start, na.rm = TRUE)) {
        stop("A target's end must be at or after its start.")
    }
    targets
}


# Text coordinates would sort alphabetically when finding a target's span.
sce_positions <- function(positions) {
    # R treats a column containing only NA as logical.
    if (is.logical(positions) && all(is.na(positions))) {
        return(as.numeric(positions))
    }
    if (!is.numeric(positions)) {
        stop("Target start and end positions must be numeric.")
    }
    supplied <- positions[!is.na(positions)]
    if (
        any(!is.finite(supplied) | supplied < 1 | supplied != floor(supplied))
    ) {
        stop("Target start and end positions must be positive whole numbers.")
    }
    positions
}
