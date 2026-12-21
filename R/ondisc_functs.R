##########################
# READ AND WRITE FUNCTIONS
##########################
legacy_conversion_plan <- paste0(
    "Before the next release, we plan to provide a converter that reads ",
    "the saved object and its count files and writes an H5MU file."
)

#' Retired functions for legacy disk-backed sceptre objects
#'
#' This development version can no longer open or save legacy disk-backed
#' sceptre objects.
#'
#' Before the next release, we plan to provide a converter that reads
#' `sceptre_object.rds`, `response.odm` and `grna.odm` and writes an H5MU file.
#' We also plan to support saving new screens directly as H5MU files.
#'
#' @param sceptre_object,directory_to_write Former object and output directory.
#' @param sceptre_object_fp,response_odm_file_fp,grna_odm_file_fp Former paths
#'   to the saved object and the response and guide count files.
#' @return Both functions stop with an error without reading or writing files.
#' @export
read_ondisc_backed_sceptre_object <- function(
    sceptre_object_fp,
    response_odm_file_fp,
    grna_odm_file_fp
) {
    .Defunct(msg = paste0(
        "This development version cannot open legacy disk-backed sceptre objects. ",
        legacy_conversion_plan
    ))
}


#' @rdname read_ondisc_backed_sceptre_object
#' @export
write_ondisc_backed_sceptre_object <- function(
    sceptre_object,
    directory_to_write
) {
    .Defunct(msg = paste0(
        "This development version no longer writes legacy disk-backed sceptre ",
        "objects. No files were written. We plan to support saving screens ",
        "as H5MU files before the next release."
    ))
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
