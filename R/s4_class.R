#' A sceptre analysis
#'
#' A `sceptre_object` holds a screen and the analysis performed on it.
#' Create one with [import_data()], [import_data_from_cellranger()] or
#' [import_data_from_parse()]. As you run each step, save the returned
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
#' For an older standalone RDS, see
#' [`updateObject()`][updateObject,sceptre_object-method]. For a three-file
#' ondisc archive, use [read_ondisc_backed_sceptre_object()].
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
new_screen <- function(response_matrix, grna_matrix, covariates) {
    if (nrow(covariates) != ncol(response_matrix)) {
        stop("Supply one covariate row per cell.", call. = FALSE)
    }
    cell_ids <- screen_cell_ids(response_matrix, grna_matrix, covariates)
    screen <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response_matrix),
        colData = S4Vectors::DataFrame(covariates, check.names = FALSE)
    )
    colnames(screen) <- cell_ids
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = grna_matrix)
    )
    colnames(guides) <- cell_ids
    SingleCellExperiment::altExp(screen, "grna", withDimnames = FALSE) <- guides
    screen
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
    supplied <- Filter(function(ids) !is.null(ids), sources)

    # If no input supplies IDs, number the cells in their existing order.
    if (length(supplied) == 0L) {
        return(as.character(seq_len(ncol(response_matrix))))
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
# For ondisc archives, the reader supplies the reopened count matrices.
upgrade_sceptre_object <- function(object, backing_counts = NULL) {
    # A current object needs work only when reopening an ondisc checkpoint.
    saved <- attributes(object)
    if (methods::is(saved$data, "SingleCellExperiment")) {
        if (is.null(backing_counts)) {
            return(object)
        }
        object@data <- new_screen(
            backing_counts$response,
            backing_counts$guide,
            get_cell_covariates(object)
        )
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

    # A standalone RDS must contain both matrices. For an archive, use
    # the matrices the reader reopened instead of any saved handles.
    if (is.null(backing_counts)) {
        has_response <- length(response) == 1L && length(dim(response[[1L]])) == 2L
        has_guide <- length(guide) == 1L && length(dim(guide[[1L]])) == 2L
        if (!has_response || !has_guide) {
            stop(
                "This sceptre_object is missing its count matrices. For an ondisc ",
                "archive, supply the RDS and both ODM files to ",
                "read_ondisc_backed_sceptre_object().",
                call. = FALSE
            )
        }
        # Raw RDS files may contain ondisc handles that cannot be reused
        # across R sessions. Only the archive reader can reconnect them.
        if (methods::is(response[[1L]], "odm") || methods::is(guide[[1L]], "odm")) {
            stop(
                "This sceptre_object has ondisc-backed counts. Supply the RDS ",
                "and both ODM files to read_ondisc_backed_sceptre_object().",
                call. = FALSE
            )
        }
        backing_counts <- list(response = response[[1L]], guide = guide[[1L]])
    }

    # Copy the shared slots to preserve settings, assignments, QC and
    # results without rerunning any analysis steps.
    upgraded <- methods::new("sceptre_object")
    state_slots <- intersect(names(saved), methods::slotNames(upgraded))
    for (slot_name in state_slots) {
        methods::slot(upgraded, slot_name, check = FALSE) <- saved[[slot_name]]
    }
    upgraded@data <- new_screen(
        backing_counts$response, backing_counts$guide, covariates
    )
    upgraded
}


#' Update a saved sceptre object
#'
#' Update a `sceptre_object` saved with the storage layout in `sceptre`
#' 0.10.0 through 0.10.3 and 0.99.0 through 0.99.1. Counts, input metadata, settings and
#' existing analysis state are carried over. A current object is returned
#' unchanged. A legacy ondisc archive requires all three files and should
#' be opened with [read_ondisc_backed_sceptre_object()].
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
            "This sceptre_object has an older storage layout. For a standalone ",
            "RDS, call sceptre::updateObject() on the loaded object. For a ",
            "legacy ondisc archive, supply all three files to ",
            "read_ondisc_backed_sceptre_object().",
            call. = FALSE
        )
    }
}
