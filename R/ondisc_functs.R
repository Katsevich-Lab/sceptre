##########################
# READ AND WRITE FUNCTIONS
##########################
#' Retired functions for three-file ondisc archives
#'
#' This development version of sceptre no longer reads or writes three-file
#' ondisc archives. Keep `sceptre_object.rds`, `response.odm` and `grna.odm`
#' together. To open an existing archive, use the version of sceptre that
#' created it.
#'
#' We plan to provide a converter to the new H5MU format before release.
#' The converter is not available in this development version.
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
        "This development version of sceptre no longer reads three-file ",
        "ondisc archives. Keep all three files together and open the archive ",
        "with the version of sceptre that created it."
    ))
}


#' @rdname read_ondisc_backed_sceptre_object
#' @export
write_ondisc_backed_sceptre_object <- function(
    sceptre_object,
    directory_to_write
) {
    .Defunct(msg = paste0(
        "This development version of sceptre no longer writes three-file ",
        "ondisc archives. No files were written."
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
