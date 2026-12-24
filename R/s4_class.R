#' A sceptre analysis
#'
#' A `sceptre_object` holds a screen and the analysis performed on it.
#' Create one with [import_data()], [import_data_from_cellranger()],
#' [import_data_from_parse()] or [import_data_from_sce()]. Save the returned
#' object to keep its settings, gRNA assignments, quality control (QC)
#' decisions and results.
#'
#' @details
#' Type the object's name or call [methods::show()] for a summary of the
#' data. Use [`print()`][print,sceptre_object-method] to see completed steps,
#' analysis parameters and available summaries. Use
#' [`plot()`][plot,sceptre_object,ANY-method] to plot the most recent step
#' when it supports plotting.
#'
#' The screen is a [SingleCellExperiment::SingleCellExperiment]. Use
#' [get_response_matrix()] for response counts, [get_grna_matrix()] for
#' gRNA counts and [get_cell_covariates()] for the covariates of each cell.
#'
#' After [assign_grnas()], [get_grna_assignments()] returns assignments for
#' all cells by default. After [run_qc()], set `apply_cellwise_qc = TRUE`
#' to keep only cells that passed cellwise QC.
#'
#' Use [get_result()] after running a calibration check, power check or
#' discovery analysis. Set `analysis` to the name of the step you ran,
#' for example `get_result(fit, analysis = "run_discovery_analysis")`.
#'
#' For older objects with both count matrices in memory, see
#' [`updateObject()`][updateObject,sceptre_object-method]. For disk-backed
#' objects, see [legacy disk-backed sceptre objects][read_ondisc_backed_sceptre_object].
#'
#' @import Matrix
#' @importClassesFrom SingleCellExperiment SingleCellExperiment
#' @importClassesFrom data.table data.table
#' @importClassesFrom tibble tbl_df
#' @name sceptre_object-class
#' @exportClass sceptre_object
setClass(
    "sceptre_object",
    slots = list(
        # raw data
        data = "SingleCellExperiment",
        covariate_matrix = "matrix",
        grna_target_data_frame = "data.frame",
        low_moi = "logical",
        covariate_names = "character",

        # analysis parameters
        discovery_pairs = "data.frame",
        positive_control_pairs = "data.frame",
        formula_object = "formula",
        side_code = "integer",
        resampling_approximation = "character",
        control_group_complement = "logical",
        run_permutations = "logical",
        n_nonzero_trt_thresh = "integer",
        n_nonzero_cntrl_thresh = "integer",
        B1 = "integer",
        B2 = "integer",
        B3 = "integer",
        grna_integration_strategy = "character",
        grna_assignment_method = "character",
        grna_assignment_hyperparameters = "list",
        multiple_testing_alpha = "numeric",
        multiple_testing_method = "character",
        cell_removal_metrics = "integer",
        cellwise_qc_thresholds = "list",

        # computed objects
        mitochondrial_gene = "logical",
        M_matrix = "matrix",
        n_nonzero_tot_vector = "integer",
        discovery_pairs_with_info = "data.frame",
        positive_control_pairs_with_info = "data.frame",
        negative_control_pairs = "data.frame",
        initial_grna_assignment_list = "list",
        grna_assignments_raw = "list",
        grna_assignments = "list",
        grnas_per_cell = "integer",
        cells_w_zero_or_twoplus_grnas = "integer",
        cells_in_use = "integer",
        n_discovery_pairs = "integer",
        n_ok_discovery_pairs = "integer",
        n_positive_control_pairs = "integer",
        n_ok_positive_control_pairs = "integer",
        calibration_group_size = "integer",
        n_calibration_pairs = "integer",
        import_grna_assignment_info = "list",
        mean_cells_per_grna = "numeric",

        # cached objects
        response_precomputations = "list",

        # flags
        last_function_called = "character",
        functs_called = "logical",

        # results
        calibration_result = "data.frame",
        power_result = "data.frame",
        discovery_result = "data.frame",

        # odm-related entries
        nuclear = "logical",
        nf_pipeline = "logical",
        integer_id = "integer",
        elements_to_analyze = "character"
    )
)


# Register the validity method that checks the integrity of a sceptre_object.
setValidity("sceptre_object", function(object) {
    screen <- object@data

    # Check that response and guide counts exist.
    if (!"counts" %in% SummarizedExperiment::assayNames(screen) ||
        !"grna" %in% SingleCellExperiment::altExpNames(screen)) {
        return("The screen must contain a response counts assay and a grna alternative experiment.")
    }
    guides <- SingleCellExperiment::altExp(screen, "grna", withDimnames = FALSE)
    if (!"counts" %in% SummarizedExperiment::assayNames(guides)) {
        return("The grna alternative experiment must contain a counts assay.")
    }

    # Check that both matrices have the same number of cells.
    if (ncol(screen) != ncol(guides)) {
        return("The response and guide counts must have the same number of cells.")
    }

    # Compare stored cell IDs when available, since shared labels can hide reordering.
    response <- SummarizedExperiment::assay(screen, "counts", withDimnames = FALSE)
    guide <- SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE)
    if (!is.null(colnames(response)) && !is.null(colnames(guide)) &&
        !identical(colnames(response), colnames(guide))) {
        return("The response and guide counts must have matching cell names in the same order.")
    }
    TRUE
})


# Assemble the response and gRNA count matrices and cell covariates
# into a SingleCellExperiment with shared cell IDs.
new_screen <- function(
    response_matrix, grna_matrix, covariates, vector_data = NULL
) {
    if (nrow(covariates) != ncol(response_matrix)) {
        stop("Supply one covariate row per cell.", call. = FALSE)
    }
    cell_ids <- screen_cell_ids(response_matrix, grna_matrix, covariates)
    columns <- S4Vectors::DataFrame(covariates, check.names = FALSE)
    rownames(columns) <- cell_ids
    parts <- split_cell_covariates(columns)
    screen <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response_matrix),
        colData = parts$annotations
    )
    SingleCellExperiment::int_colData(screen)$sceptre <- parts$metrics

    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = grna_matrix),
        rowData = vector_data$annotations
    )
    colnames(guides) <- cell_ids
    SingleCellExperiment::altExp(screen, "grna", withDimnames = FALSE) <- guides

    # Storing both matrices in the screen keeps their columns aligned
    # when users select or reorder cells.
    if (!is.null(vector_data)) {
        vector_experiment <- SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = vector_data$counts)
        )
        colnames(vector_experiment) <- cell_ids
        SingleCellExperiment::altExp(screen, "vector", withDimnames = FALSE) <- vector_experiment
    }
    screen
}


# Keep cell annotations in colData and sceptre's QC metrics in int_colData.
# The getter needs the original column order because the automatic formula
# uses that order, whereas the covariate_names slot is sorted for display.
split_cell_covariates <- function(columns) {
    computed <- names(columns) %in% computed_covariate_names
    metrics <- columns[, computed, drop = FALSE]
    S4Vectors::metadata(metrics)$covariate_names <- names(columns)
    list(metrics = metrics, annotations = columns[, !computed, drop = FALSE])
}


# Return one set of cell IDs shared by both count matrices and the covariates.
screen_cell_ids <- function(response_matrix, grna_matrix, covariates) {
    # R gives data frames automatic row numbers. Only explicitly supplied
    # row names count as cell IDs and give a positive signed row count.
    has_explicit_row_names <- .row_names_info(covariates, 1L) > 0L

    # Collect cell IDs from whichever inputs supply them.
    sources <- list(
        response = colnames(response_matrix),
        guide = colnames(grna_matrix),
        covariates = if (has_explicit_row_names) rownames(covariates)
    )
    resolve_cell_ids(sources, ncol(response_matrix))
}


# Check all supplied cell labels before choosing a shared set of IDs.
resolve_cell_ids <- function(sources, n_cells) {
    supplied <- Filter(function(ids) !is.null(ids), sources)

    # The file format uses the cell_ prefix to distinguish generated IDs
    # from row positions. Keep supplied IDs even when they look numeric.
    if (length(supplied) == 0L) {
        return(paste0("cell_", seq_len(n_cells), recycle0 = TRUE))
    }

    # Use the first available set of IDs as the reference.
    # Each cell must have a unique, nonempty ID.
    cell_ids <- supplied[[1L]]
    if (anyNA(cell_ids) || any(!nzchar(cell_ids)) || anyDuplicated(cell_ids)) {
        stop("Cell IDs must be nonempty and unique.", call. = FALSE)
    }

    # If other inputs supply IDs, check that they list the same cells
    # in the same order. We never reorder the counts.
    for (other_ids in supplied[-1L]) {
        if (!identical(other_ids, cell_ids)) {
            stop(
                "Supplied cell IDs must be identical and in the same order.",
                call. = FALSE
            )
        }
    }
    cell_ids
}


# Upgrade an older sceptre object by moving its counts and cell covariates
# into a SingleCellExperiment while preserving the saved analysis state.
upgrade_sceptre_object <- function(object) {
    saved <- attributes(object)
    if (methods::is(saved$data, "SingleCellExperiment")) {
        screen <- saved$data
        metrics <- SingleCellExperiment::int_colData(screen)[["sceptre"]]
        if (is.null(metrics)) {
            # Matrix imports previously stored all covariates in colData.
            parts <- split_cell_covariates(SummarizedExperiment::colData(screen))
            SummarizedExperiment::colData(screen) <- parts$annotations
        } else if (is.null(S4Vectors::metadata(metrics)$covariate_names)) {
            # Annotated screens already have the original colData. Only
            # remove the extra columns duplicated alongside the metrics.
            parts <- split_cell_covariates(metrics)
        } else {
            return(object)
        }
        SingleCellExperiment::int_colData(screen)$sceptre <- parts$metrics
        object@data <- screen
        return(object)
    }

    # Older objects have no version field. Identify the layout by the
    # saved attributes, since the current class no longer has these slots.
    response <- saved$response_matrix
    guide <- saved$grna_matrix
    covariates <- saved$covariate_data_frame
    legacy_layout <- is.list(response) && is.list(guide) && is.data.frame(covariates)
    if (!legacy_layout) {
        stop(
            "Unsupported sceptre_object storage layout. Open it with the ",
            "version that created it and export its inputs or results.",
            call. = FALSE
        )
    }

    # A standalone RDS must contain both matrices. Saved ondisc handles
    # cannot reliably reopen the count files in another R session.
    has_response <- length(response) == 1L && length(dim(response[[1L]])) == 2L
    has_guide <- length(guide) == 1L && length(dim(guide[[1L]])) == 2L
    if (!has_response || !has_guide) {
        stop(
            "This sceptre_object is missing one or both count matrices. ",
            "updateObject() requires both matrices in memory. ",
            legacy_conversion_plan,
            call. = FALSE
        )
    }
    if (methods::is(response[[1L]], "odm") || methods::is(guide[[1L]], "odm")) {
        stop(
            "updateObject() cannot upgrade legacy disk-backed sceptre objects. ",
            legacy_conversion_plan,
            call. = FALSE
        )
    }

    # Copy the shared slots to preserve settings, assignments, QC and
    # results without rerunning any analysis steps.
    upgraded <- methods::new("sceptre_object")
    state_slots <- intersect(names(saved), methods::slotNames(upgraded))
    for (slot_name in state_slots) {
        methods::slot(upgraded, slot_name, check = FALSE) <- saved[[slot_name]]
    }
    upgraded@data <- new_screen(response[[1L]], guide[[1L]], covariates)
    upgraded
}


#' Update a saved sceptre object
#'
#' `updateObject()` upgrades a `sceptre_object` from sceptre 0.10.0 through
#' 0.10.3 or 0.99.0 through 0.99.1 when both count matrices are in memory.
#' It preserves counts, input metadata, settings and analysis state.
#' It returns a current object unchanged.
#'
#' We plan to provide a separate converter for
#' [legacy disk-backed sceptre objects][read_ondisc_backed_sceptre_object]
#' before the next release.
#'
#' For a standalone RDS that contains its counts, run
#' `fit <- sceptre::updateObject(readRDS("fit.rds"))`. To keep the
#' upgrade, save the returned object with `saveRDS(fit, "fit-upgraded.rds")`.
#' The update leaves the source file intact.
#'
#' @param object A `sceptre_object`.
#' @param ... Additional arguments to the Bioconductor generic.
#' @param verbose Whether to report validation in the Bioconductor generic.
#' @return The upgraded `sceptre_object`.
#' @importFrom BiocGenerics updateObject
#' @exportMethod updateObject
#' @name updateObject,sceptre_object-method
#' @aliases updateObject-sceptre_object-method
#' @examples
#' data("lowmoi_example_data")
#' fit <- import_data(
#'   response_matrix = lowmoi_example_data$response_matrix,
#'   grna_matrix = lowmoi_example_data$grna_matrix,
#'   grna_target_data_frame = lowmoi_example_data$grna_target_data_frame,
#'   moi = "low"
#' )
#' # A current object needs no upgrade.
#' identical(updateObject(fit), fit)
setMethod(
    "updateObject",
    signature = signature("sceptre_object"),
    function(object, ..., verbose = FALSE) {
        upgrade_sceptre_object(object)
    }
)


# Older sceptre objects lack the data slot. Stop with upgrade instructions
# before a getter or analysis step tries to use it.
check_sceptre_layout <- function(object) {
    if (!methods::.hasSlot(object, "data")) {
        stop(
            "This sceptre_object has an older storage layout. If both count ",
            "matrices are in memory, call sceptre::updateObject() on the object. ",
            "For legacy disk-backed sceptre objects, we plan to provide an ",
            "H5MU converter before the next release.",
            call. = FALSE
        )
    }
}
