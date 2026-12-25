#' Import an annotated SingleCellExperiment
#'
#' Supply in-memory `counts` assays for the responses and the `grna`
#' alternative experiment. Use nonnegative whole-number UMI counts as in
#' [import_data()]. Stored row names must match the experiment's
#' feature IDs in order. Give each annotation used by sceptre a unique name.
#'
#' In guide `rowData`, supply a `grna_target` for every guide. Use
#' `"non-targeting"` for controls. With `vector_id`, sceptre keeps the guide
#' counts and stores their sums in a reserved `vector` alternative experiment.
#' For a factor `vector_id`, the levels determine vector order. Otherwise
#' vectors appear in order of first occurrence. Maximum assignment breaks
#' ties in favor of the first vector.
#'
#' For [construct_cis_pairs()], supply `target_chr`, `target_start` and
#' `target_end` in guide `rowData`, or use `chr`, `start` and `end`.
#' Positions are positive integers, 1-based and inclusive. Leave all three
#' fields missing for unlocated guides. Guides on a vector must share a
#' chromosome or all lack coordinates. Guide `rowRanges` are ignored.
#'
#' For mitochondrial QC, sceptre checks `rowData(sce)$gene_name` for the
#' `MT-` prefix, falling back to response IDs when that column is absent.
#' Supply gene symbols if IDs are Ensembl IDs. With no matches, sceptre
#' skips mitochondrial QC.
#'
#' Cell order must agree across assays, alternative experiments and reduced
#' dimensions. Import keeps the screen's cell IDs, falling back to stored
#' barcodes, then `cell_1`, `cell_2`, ... in order.
#' After a rename, an experiment may retain its original barcodes if they
#' share no IDs with the new names. Stored labels within it must agree.
#'
#' All `colData(sce)` columns become `extra_covariates` as in [import_data()].
#' Give each column a unique name and one numeric, logical, character or
#' factor value per cell. Split matrices into separate columns before import.
#' Missing and infinite values are not allowed. The default formula considers
#' every column.
#' The names `response_n_nonzero`, `response_n_umis`, `response_p_mito`,
#' `grna_n_nonzero` and `grna_n_umis` are reserved for computed QC metrics.
#'
#' @param sce A [SingleCellExperiment::SingleCellExperiment] with cells in columns.
#' @inheritParams import_data
#' @return A [sceptre_object-class] containing a copy of the screen with
#'   its other assays, alternative experiments, annotations and reduced
#'   dimensions intact. [get_cell_covariates()] returns the computed QC
#'   metrics followed by the original columns of `colData(sce)`.
#'   Import leaves `sce` unchanged.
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
    # Read each experiment's own cell IDs. By default, altExps() replaces
    # them with the screen's IDs, which can hide a different cell order.
    experiments <- SingleCellExperiment::altExps(sce, withDimnames = FALSE)
    if (sum(names(experiments) %in% "grna") != 1L) {
        stop("Supply one alternative experiment named `grna`.")
    }
    if ("vector" %in% names(experiments)) {
        stop("Rename the `vector` experiment. This name is reserved for sums.")
    }

    guides <- experiments[["grna"]]
    cell_ids <- sce_cell_ids(sce, experiments)
    colnames(sce) <- colnames(guides) <- cell_ids

    # We identify mitochondrial genes by the MT- prefix in their symbols.
    # Use row names only when the screen has no gene_name column.
    responses <- SummarizedExperiment::rowData(sce)
    gene_names <- sce_annotation(
        responses,
        "gene_name",
        default = rownames(sce)
    )

    # Formulas refer to columns by name. A blank name can become Var.1
    # during conversion, and two columns named batch make ~ batch ambiguous.
    cell_metadata <- SummarizedExperiment::colData(sce)
    fields <- names(cell_metadata)
    if (
        anyNA(fields) || any(!nzchar(trimws(fields))) || anyDuplicated(fields)
    ) {
        stop("Give each column of `colData(sce)` a nonblank, unique name.")
    }

    # as.data.frame() would split a matrix or nested table into several
    # covariates, each eligible for inclusion in the default formula.
    for (field in fields) {
        if (!is.null(dim(cell_metadata[[field]]))) {
            stop("Supply one value per cell in `colData(sce)$", field, "`.")
        }
    }

    # Matrix import takes vector order from the target table. Put that
    # table in factor level order without moving the guide counts.
    targets <- sce_targets(guides)
    if (is.factor(targets$vector_id)) {
        targets <- targets[order(targets$vector_id), , drop = FALSE]
    }

    # Use the same covariate checks, vector sums and QC as matrix import.
    sceptre_object <- import_data(
        response_matrix = sce_counts(sce, "response"),
        grna_matrix = sce_counts(guides, "grna"),
        grna_target_data_frame = targets,
        moi = moi,
        extra_covariates = as.data.frame(cell_metadata, optional = TRUE),
        response_names = as.character(gene_names)
    )

    # import_data() builds a new screen from the two count matrices.
    # Put the processed counts back into the annotated screen so we keep
    # the user's other assays and annotations.
    processed <- sceptre_object@data

    # Read individual guides from the grna experiment. With vector_id,
    # get_grna_matrix() would give us the vector sums instead.
    raw_guides <- SingleCellExperiment::altExp(processed, "grna")

    # Replace only the counts. By default, the setter also rewrites the
    # labels on other assays, which can erase their original barcodes.
    SummarizedExperiment::assay(sce, "counts", withDimnames = FALSE) <-
        get_screen_counts(processed)
    SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE) <-
        get_screen_counts(raw_guides)
    SingleCellExperiment::altExp(sce, "grna") <- guides
    if (has_vector_counts(processed)) {
        SingleCellExperiment::altExp(sce, "vector") <-
            SingleCellExperiment::altExp(processed, "vector")
    }

    # import_data() returns both QC metrics and the user's cell annotations.
    # Copy just the new metrics to preserve metadata on the original columns.
    # Keep the same column order because it sets the default formula order.
    covariates <- SummarizedExperiment::colData(processed)
    metric_names <- setdiff(names(covariates), names(cell_metadata))
    cell_metadata[metric_names] <- covariates[metric_names]
    SummarizedExperiment::colData(sce) <- cell_metadata[names(covariates)]

    sceptre_object@data <- sce
    sceptre_object
}


# Read a named column from rowData() as a vector with one value per
# response or guide. If the column is absent, return the caller's default
# (NULL unless supplied). Missing values in an existing column stay missing.
sce_annotation <- function(annotations, field, default = NULL) {
    # With duplicate names, [[field]] would silently pick the first column.
    if (sum(names(annotations) %in% field) > 1L) {
        stop("Repeated column in rowData: ", field)
    }
    values <- annotations[[field]]
    if (is.null(values)) {
        return(default)
    }

    # An Rle is a run-length encoded vector. For three consecutive guides
    # on chr1, it stores "chr1" once with a repeat count of 3. Expand it
    # to an ordinary R vector before checking for one value per row.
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


# Return the experiment's in-memory count matrix with its feature and cell IDs.
sce_counts <- function(experiment, label) {
    if (sum(SummarizedExperiment::assayNames(experiment) %in% "counts") != 1L) {
        stop("Supply one `counts` assay in the ", label, " experiment.")
    }
    ids <- rownames(experiment)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
        stop("Supply a nonblank ID for each row of the ", label, " experiment.")
    }

    # Suppose the matrix lists g2 first but the experiment lists g1 first.
    # By default, assay() would label the first row g1 even though it holds
    # g2's counts. Use withDimnames = FALSE to check the matrix's own IDs.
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


# Return one cell ID per column, in the order shared across the screen.
# Prefer the screen's names, then stored barcodes, then cell_1, cell_2, ...
sce_cell_ids <- function(sce, experiments) {
    stored_ids <- function(experiment) {
        assays <- SummarizedExperiment::assays(experiment, withDimnames = FALSE)
        labels <- Filter(Negate(is.null), lapply(assays, colnames))
        if (length(labels)) resolve_cell_ids(labels, ncol(experiment))
    }

    # Assays store cells in columns. Reduced dimensions such as PCA store
    # one cell per row. Compare their labels before applying the screen's IDs.
    embeddings <- SingleCellExperiment::reducedDims(sce, withDimnames = FALSE)
    sources <- c(
        list(stored_ids(sce)),
        lapply(experiments, colnames),
        lapply(experiments, stored_ids),
        lapply(embeddings, rownames)
    )
    current <- colnames(sce)
    if (is.null(current)) {
        return(resolve_cell_ids(sources, ncol(sce)))
    }

    # After a rename, some assays can still have the original barcodes.
    # They must agree on the old names and order. Allow A,B to become X,Y,
    # but reject overlapping names because A,B to B,A could hide a swap.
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


# Build the guide-to-target table that import_data() expects, one row per
# guide. Read target coordinates from rowData() because rowRanges() can
# describe where the guide binds, which may differ from its target's location.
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
        if (!is.factor(vector_id)) {
            vector_id <- as.character(vector_id)
        }
        targets$vector_id <- vector_id
    }

    # Accept either target_chr, target_start, target_end or chr, start, end.
    # Mixing the two would make it unclear which coordinates to use.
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
        stop("Supply chr, start and end together for target coordinates.")
    }
    targets$chr <- as.character(sce_annotation(annotations, fields[1L]))
    targets$start <- sce_positions(sce_annotation(annotations, fields[2L]))
    targets$end <- sce_positions(sce_annotation(annotations, fields[3L]))
    missing <- is.na(targets$chr) + is.na(targets$start) + is.na(targets$end)
    if (any(missing %in% 1:2)) {
        stop("Supply all three target coordinates or none for each guide.")
    }
    if (any(trimws(targets$chr) == "", na.rm = TRUE)) {
        stop("Supply a nonblank target chromosome.")
    }
    if (any(targets$end < targets$start, na.rm = TRUE)) {
        stop("A target's end must be at or after its start.")
    }
    targets
}


# Return numeric start or end positions, allowing NA for unlocated targets.
# Finding the leftmost position as text would put "101" before "90".
sce_positions <- function(positions) {
    # A column created with rep(NA, n) has type logical in R.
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
