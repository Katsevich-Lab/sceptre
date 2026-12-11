##########################
# READ AND WRITE FUNCTIONS
##########################
#' Write or read an `ondisc`-backed `sceptre_object`
#'
#' `write_ondisc_backed_sceptre_object()` and
#' `read_ondisc_backed_sceptre_object()` enable the writing and reading of
#' `ondisc`-backed `sceptre_object`s, respectively. First,
#' `write_ondisc_backed_sceptre_object()` writes an `ondisc`-backed
#' `sceptre_object` to disk, creating a file `sceptre_object.rds` in the
#' specified directory. Next, `read_ondisc_backed_sceptre_object()` reads and
#' initializes a `sceptre_object` from a `sceptre_object.rds` file,
#' `response.odm` file, and `grna.odm` file stored on disk.
#'
#' @param sceptre_object a `sceptre_object`
#' @param directory_to_write the directory in which to write the
#' `sceptre_object.rds` file
#' @param sceptre_object_fp file path to a `sceptre_object.rds` file
#' @param response_odm_file_fp file path to the backing `.odm` file for the
#' response modality
#' @param grna_odm_file_fp file path to the backing `.odm` file for the gRNA
#' modality
#'
#' @return `write_ondisc_backed_sceptre_object()` returns NULL, and
#' `read_ondisc_backed_sceptre_object()` returns an `ondisc`-backed
#' `sceptre_object`
#' @export
#' @examples
#' data(lowmoi_example_data)
#' # 1. create ondisc-backed sceptre_object
#' sceptre_object <- import_data(
#'   response_matrix = lowmoi_example_data$response_matrix,
#'   grna_matrix = lowmoi_example_data$grna_matrix,
#'   grna_target_data_frame = lowmoi_example_data$grna_target_data_frame,
#'   extra_covariates = lowmoi_example_data$extra_covariates,
#'   moi = "low",
#'   use_ondisc = TRUE,
#'   directory_to_write = tempdir()
#' )
#'
#' # 2. write
#' write_ondisc_backed_sceptre_object(
#'   sceptre_object = sceptre_object,
#'   directory_to_write = tempdir()
#' )
#'
#' # 3. read
#' rm(sceptre_object)
#' sceptre_object <- read_ondisc_backed_sceptre_object(
#'   sceptre_object_fp = paste0(tempdir(), "/sceptre_object.rds"),
#'   response_odm_file_fp = paste0(tempdir(), "/response.odm"),
#'   grna_odm_file_fp = paste0(tempdir(), "/grna.odm")
#' )
read_ondisc_backed_sceptre_object <- function(
    sceptre_object_fp,
    response_odm_file_fp,
    grna_odm_file_fp
) {
    # read in objects
    sceptre_object_fp <- prepare_ondisc_file_path(
        sceptre_object_fp,
        "`sceptre_object_fp`"
    )
    response_odm_file_fp <- prepare_ondisc_file_path(
        response_odm_file_fp,
        "`response_odm_file_fp`"
    )
    grna_odm_file_fp <- prepare_ondisc_file_path(
        grna_odm_file_fp,
        "`grna_odm_file_fp`"
    )
    sceptre_object <- readRDS(sceptre_object_fp)
    if (!methods::is(sceptre_object, "sceptre_object") ||
        !methods::.hasSlot(sceptre_object, "integer_id") ||
        length(sceptre_object@integer_id) != 1L ||
        is.na(sceptre_object@integer_id)) {
        stop("The RDS file must contain a sceptre_object with an ondisc archive ID.")
    }
    response_odm <- ondisc::initialize_odm_from_backing_file(
        response_odm_file_fp
    )
    grna_odm <- ondisc::initialize_odm_from_backing_file(grna_odm_file_fp)
    # check for concordance of integer ids
    if (sceptre_object@integer_id != response_odm@integer_id) {
        stop(
            "The `sceptre_object` and `response_odm` have distinct IDs. The `sceptre_object` likely is associated with a different backing .odm file."
        )
    }
    if (sceptre_object@integer_id != grna_odm@integer_id) {
        stop(
            "The `sceptre_object` and `grna_odm` have distinct IDs. The `sceptre_object` likely is associated with a different backing .odm file."
        )
    }
    # Reconnect the counts before constructing the SCE for an older archive.
    upgraded <- upgrade_sceptre_object(
        sceptre_object, list(response = response_odm, guide = grna_odm)
    )
    methods::validObject(upgraded)
    upgraded
}


#' @rdname read_ondisc_backed_sceptre_object
#' @export
write_ondisc_backed_sceptre_object <- function(
    sceptre_object,
    directory_to_write
) {
    # Preserve the legacy file layout without serializing counts or ODM paths.
    if (methods::.hasSlot(sceptre_object, "data")) {
        attr(sceptre_object, "covariate_data_frame") <- get_cell_covariates(sceptre_object)
        attr(sceptre_object, "data") <- NULL
    }
    attr(sceptre_object, "response_matrix") <- list()
    attr(sceptre_object, "grna_matrix") <- list()
    # check that dir exists
    directory_to_write <- prepare_directory_to_write(directory_to_write)
    saveRDS(sceptre_object, file.path(directory_to_write, "sceptre_object.rds"))
}


###########################
# PIPELINE HELPER FUNCTIONS
###########################
get_id_vect <- function(v, pod_size) {
    n_elements <- length(v)
    breaks <- round(n_elements / pod_size)
    if (breaks >= 2) {
        as.integer(cut(seq(1, n_elements), breaks))
    } else {
        rep(1L, n_elements)
    }
}

write_vector <- function(vector, file_name) {
    file_con <- file(file_name)
    on.exit(close(file_con), add = TRUE)
    writeLines(as.character(vector), file_con)
}
