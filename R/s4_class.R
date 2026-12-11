#' A sceptre analysis
#'
#' A `sceptre_object` holds the input screen, analysis settings, intermediate
#' calculations and results. Use [import_data()], [import_data_from_cellranger()],
#' [import_data_from_parse()] or [import_data_from_sce()] to create one.
#'
#' The screen is a [SingleCellExperiment::SingleCellExperiment]. It holds
#' response counts in its `counts` assay, guide counts in the `counts` assay
#' of the `grna` alternative experiment, and cell covariates in `colData`.
#' Use [get_response_matrix()], [get_grna_matrix()] and [get_cell_covariates()]
#' to get these fields. Use [get_grna_assignments()] and [get_result()] to
#' retrieve assignments and results. Use [updateObject()] on older objects.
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


setValidity("sceptre_object", function(object) {
    screen <- object@data
    empty_prototype <- identical(dim(screen), c(0L, 0L)) &&
        length(object@functs_called) == 0L
    if (empty_prototype) {
        return(TRUE)
    }
    if (!"counts" %in% SummarizedExperiment::assayNames(screen) ||
        !"grna" %in% SingleCellExperiment::altExpNames(screen)) {
        return("The screen must contain a response counts assay and a grna alternative experiment.")
    }
    guides <- SingleCellExperiment::altExp(screen, "grna", withDimnames = FALSE)
    if (!"counts" %in% SummarizedExperiment::assayNames(guides)) {
        return("The grna alternative experiment must contain a counts assay.")
    }
    if (ncol(screen) != ncol(guides)) {
        return("The response and guide counts must have the same number of cells.")
    }
    response <- SummarizedExperiment::assay(screen, "counts", withDimnames = FALSE)
    guide <- SummarizedExperiment::assay(guides, "counts", withDimnames = FALSE)
    if (!is.null(colnames(response)) && !is.null(colnames(guide)) &&
        !identical(colnames(response), colnames(guide))) {
        return("The response and guide counts must have matching cell names in the same order.")
    }
    TRUE
})


# Build both assays on one cell axis while leaving the stored matrices intact.
new_screen <- function(response_matrix, grna_matrix, covariates) {
    cell_ids <- screen_cell_ids(response_matrix, grna_matrix, covariates)
    screen <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = response_matrix)
    )
    # Legacy Nextflow archives saved after QC may have dropped the covariates.
    if (nrow(covariates) > 0L || ncol(covariates) > 0L) {
        SummarizedExperiment::colData(screen) <- S4Vectors::DataFrame(
            covariates, check.names = FALSE
        )
    }
    colnames(screen) <- cell_ids
    guides <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = grna_matrix)
    )
    colnames(guides) <- cell_ids
    SingleCellExperiment::altExp(screen, "grna", withDimnames = FALSE) <- guides
    screen
}


# Check supplied labels before applying the shared names to either assay.
screen_cell_ids <- function(response_matrix, grna_matrix, covariates) {
    covariate_ids <- if (.row_names_info(covariates, 1L) > 0L) {
        rownames(covariates)
    }
    input_ids <- Filter(Negate(is.null), list(
        colnames(response_matrix), colnames(grna_matrix), covariate_ids
    ))
    if (length(input_ids) == 0L) {
        return(as.character(seq_len(ncol(response_matrix))))
    }
    ids <- input_ids[[1L]]
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        stop("Cell IDs must be nonempty and unique.", call. = FALSE)
    }
    if (!all(vapply(input_ids, identical, logical(1L), y = ids))) {
        stop("Supplied cell IDs must be identical and in the same order.", call. = FALSE)
    }
    ids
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
setMethod(
    "updateObject",
    signature = signature("sceptre_object"),
    function(object, ..., verbose = FALSE) {
        upgrade_sceptre_object(object)
    }
)


# Give users upgrade instructions before attempting to read a missing screen.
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


# Preserve saved analysis state and use reopened counts when supplied by the archive reader.
upgrade_sceptre_object <- function(object, backing_counts = NULL) {
    saved <- attributes(object)
    if (methods::is(saved$data, "SingleCellExperiment")) {
        if (!is.null(backing_counts)) {
            object@data <- new_screen(
                backing_counts$response, backing_counts$guide, get_cell_covariates(object)
            )
        }
        return(object)
    }
    response <- saved$response_matrix
    guide <- saved$grna_matrix
    covariates <- saved$covariate_data_frame
    if (!is.list(response) || !is.list(guide) || !is.data.frame(covariates)) {
        stop(
            "Unsupported sceptre_object storage layout. Open it with the ",
            "version that created it and export its inputs or results.",
            call. = FALSE
        )
    }
    if (is.null(backing_counts)) {
        if (length(response) != 1L || length(dim(response[[1L]])) != 2L ||
            length(guide) != 1L || length(dim(guide[[1L]])) != 2L) {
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
