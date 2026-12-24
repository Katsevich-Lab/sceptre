############
# R MATRICES
############
#' Import data
#'
#' `import_data()` imports data from a collection of R objects to create a
#' `sceptre_object`. Users can create either a standard `sceptre` object or an
#' `ondisc`-backed `sceptre` object; the latter is more appropriate for
#' large-scale data. See
#' \href{https://timothy-barry.github.io/sceptre-book/import-data.html#import-data-from-a-collection-of-r-objects}{Chapter 1 of the manual}
#' for more detailed information about this function.
#'
#' Supply nonnegative whole-number UMI counts in both matrices.
#' R may store these counts as integers or doubles.
#'
#' @param response_matrix a matrix of response UMI counts, with responses in
#' rows and cells in columns. The matrix should be of type `"matrix"`,
#' `"dgCMatrix"`, `"dgRMatrix"`, or `"dgTMatrix"`. The row names of the matrix
#' should give the response IDs. The column names, when supplied, should give
#' the cell IDs.
#' @param grna_matrix a matrix of gRNA UMI counts, with gRNAs in rows and cells
#' in columns. The matrix should be of type `"matrix"`, `"dgCMatrix"`,
#' `"dgRMatrix"`, or `"dgTMatrix"`. The row names of the matrix should give the
#' gRNA IDs. The column names, when supplied, should give the cell IDs.
#' @param grna_target_data_frame a data frame containing columns `grna_id` and
#' `grna_target` mapping each individual gRNA to its target. Non-targeting gRNAs
#' should be assigned a label of "non-targeting". Optionally,
#' `grna_target_data_frame` can contain columns `chr`, `start`, and `end`,
#' giving the chromosome, start coordinate, and end coordiante, respectively, of
#' each gRNA. Additionally, `grna_target_data_frame` can contain the column
#' `vector_id` specifying the vector to which a given gRNA belongs.
#' List each `grna_id` at most once. With `vector_id`, supply a nonempty ID
#' for every listed guide. Neither guide nor vector IDs may contain `&` or
#' equal `"non-targeting"`. A vector may share an ID with one of its own
#' guides. Guides on one vector must share a target and, if supplied, a
#' chromosome. For cis pairs, sceptre uses their smallest start and largest end.
#' Import retains the original guides and sums mapped counts by vector
#' before computing cell covariates. Guides absent from the table contribute
#' to no vector.
#' @param moi a string indicating the MOI of the dataset, either "low" or
#' "high".
#' @param extra_covariates (optional) a data frame containing extra covariates
#' (e.g., batch, biological replicate) beyond those that `sceptre` can compute.
#' The columns of both matrices and the rows of `extra_covariates` must
#' follow the same cell order, even when unnamed. Column names of either
#' matrix or explicit row names of `extra_covariates` can supply the shared
#' cell IDs. All supplied IDs must match in order and be unique and nonempty.
#' If no input supplies IDs, `import_data()` assigns `"cell_1"`, `"cell_2"`, ...
#' in column order. Automatic row numbers do not count as supplied IDs.
#' @param response_names (optional) a vector of human-readable response names;
#' names with the prefix "MT-" are taken as mitochondrial genes and are used to
#' compute the covariate `response_p_mito`.
#' @param metadata A named list describing the experiment, for example
#'   `list(organism = "Homo sapiens", genome_build = "GRCh38")`.
#'   sceptre stores it in the screen's metadata. Supply cell-level variables
#'   such as batch in `extra_covariates`.
#' @param use_ondisc (default `FALSE`) a logical value (i.e., `TRUE` or `FALSE`)
#' indicating whether to create an `ondisc`-backed `sceptre_object` (`TRUE`) or
#' a standard `sceptre_object` (`FALSE`).
#' @param directory_to_write (optional) a file path to a directory in which to
#' write the backing `.odm` files for the response and gRNA expression matrices.
#' Must be supplied if `use_ondisc` is set to `TRUE`.
#'
#' @return an initialized `sceptre_object`
#' @export
#' @examples
#' data("lowmoi_example_data")
#' # 1. initialize a standard sceptre_object from R objects
#' sceptre_object <- import_data(
#'   response_matrix = lowmoi_example_data$response_matrix,
#'   grna_matrix = lowmoi_example_data$grna_matrix,
#'   grna_target_data_frame = lowmoi_example_data$grna_target_data_frame,
#'   extra_covariates = lowmoi_example_data$extra_covariates,
#'   moi = "low"
#' )
#'
#' # 2. initialize an ondisc-backed sceptre_object from R objects
#' sceptre_object <- import_data(
#'   response_matrix = lowmoi_example_data$response_matrix,
#'   grna_matrix = lowmoi_example_data$grna_matrix,
#'   grna_target_data_frame = lowmoi_example_data$grna_target_data_frame,
#'   extra_covariates = lowmoi_example_data$extra_covariates,
#'   moi = "low",
#'   use_ondisc = TRUE,
#'   directory_to_write = tempdir()
#' )
import_data <- function(
    response_matrix,
    grna_matrix,
    grna_target_data_frame,
    moi,
    extra_covariates = data.frame(),
    response_names = NA_character_,
    use_ondisc = FALSE,
    directory_to_write = NULL,
    metadata = list()
) {
    check_screen_metadata(metadata)
    sceptre_object <- if (use_ondisc) {
        import_data_use_ondisc(
            response_matrix,
            grna_matrix,
            grna_target_data_frame,
            moi,
            extra_covariates,
            response_names,
            directory_to_write
        )
    } else {
        import_data_memory(
            response_matrix,
            grna_matrix,
            grna_target_data_frame,
            moi,
            extra_covariates,
            response_names
        )
    }
    S4Vectors::metadata(sceptre_object@data) <- metadata
    # In-memory import has always returned the object invisibly.
    if (use_ondisc) sceptre_object else invisible(sceptre_object)
}

# memory
import_data_memory <- function(
    response_matrix,
    grna_matrix,
    grna_target_data_frame,
    moi,
    extra_covariates,
    response_names
) {
    #  perform initial check
    check_import_data_inputs(
        response_matrix,
        grna_matrix,
        grna_target_data_frame,
        moi,
        extra_covariates
    ) |>
        invisible()

    # Keep the original guide counts. If the table includes vector_id,
    # use the summed counts for each vector to compute cell covariates.
    processed_inputs <- process_covariates_and_matrices(
        response_matrix = response_matrix,
        grna_matrix = grna_matrix,
        grna_target_data_frame = grna_target_data_frame,
        extra_covariates = extra_covariates,
        response_names = response_names
    )
    # initialize the sceptre_object
    sceptre_object <- init_sceptre_object(
        response_matrix = processed_inputs$response_matrix,
        grna_matrix = processed_inputs$grna_matrix,
        covariate_data_frame = processed_inputs$covariate_data_frame,
        moi = moi,
        grna_target_data_frame = processed_inputs$targets,
        response_names = response_names,
        guide_data = processed_inputs$guide_data
    )
}

# 1. ondisc
import_data_use_ondisc <- function(
    response_matrix,
    grna_matrix,
    grna_target_data_frame,
    moi,
    extra_covariates,
    response_names,
    directory_to_write
) {
    #  perform initial check
    check_import_data_inputs(
        response_matrix,
        grna_matrix,
        grna_target_data_frame,
        moi,
        extra_covariates
    ) |>
        invisible()
    # check directory_to_write
    directory_to_write <- prepare_directory_to_write(directory_to_write)

    # Keep the original guide counts. If the table includes vector_id,
    # use the summed counts for each vector to compute cell covariates.
    processed_inputs <- process_covariates_and_matrices(
        response_matrix = response_matrix,
        grna_matrix = grna_matrix,
        grna_target_data_frame = grna_target_data_frame,
        extra_covariates = extra_covariates,
        response_names = response_names
    )
    response_matrix <- processed_inputs$response_matrix
    grna_matrix <- processed_inputs$grna_matrix
    covariate_data_frame <- processed_inputs$covariate_data_frame

    # ODMs drop matrix column names. Preserve the shared cell IDs
    # on the covariates before writing either matrix to disk.
    rownames(covariate_data_frame) <- screen_cell_ids(
        response_matrix, grna_matrix, covariate_data_frame
    )

    # write matrices to disk
    integer_id <- sample(x = seq(0L, .Machine$integer.max), size = 1L)
    out <- write_matrices_to_disk(
        response_matrix = response_matrix,
        grna_matrix = grna_matrix,
        directory_to_write = directory_to_write,
        integer_id = integer_id
    )

    # initialize the sceptre_object
    sceptre_object <- init_sceptre_object(
        response_matrix = out$response_matrix,
        grna_matrix = out$grna_matrix,
        covariate_data_frame = covariate_data_frame,
        moi = moi,
        grna_target_data_frame = processed_inputs$targets,
        response_names = response_names,
        guide_data = processed_inputs$guide_data
    )

    # add integer id
    sceptre_object@integer_id <- integer_id
    return(sceptre_object)
}


############
# CELLRANGER
############
#' Import data from Cell Ranger
#'
#' `import_data_from_cellranger()` imports data from the output of one or more
#' calls to Cell Ranger count. Each directory supplied as an input to this
#' function should be in feature-barcode format, containing the files
#' `features.tsv.gz` and `matrix.mtx.gz` (and optionally `barcodes.tsv.gz`).
#' For standard in-memory objects, when every supplied directory contains a
#' barcode file, the cell barcodes are retained as the column names of the
#' response and gRNA matrices and the row names of the cell covariate data frame.
#' When multiple directories are supplied, the retained cell barcodes are
#' prefixed with their batch identifiers (for example, `b1_` and `b2_`) to keep
#' the cell IDs unique and stable across imports.
#' If no directory supplies barcodes and no covariate row names supply IDs,
#' sceptre assigns `"cell_1"`, `"cell_2"`, ... in column order.
#' Supplying barcode files for only some directories is an error.
#' For standard in-memory objects, a malformed matrix file (for example, one
#' with an entry outside the dimensions declared in its header), a matrix file
#' that lists the same (feature, cell) entry more than once, or a matrix file
#' whose number of rows differs from the number of rows of `features.tsv`, is an
#' error.
#' Users can create either a standard `sceptre` object or an `ondisc`-backed
#' `sceptre` object; the latter is more appropriate for large-scale data. See
#' \href{https://timothy-barry.github.io/sceptre-book/sceptre.html#sec-whole_game_import_data}{the introductory chapter}
#' or
#' \href{https://timothy-barry.github.io/sceptre-book/import-data.html}{Chapter 1}
#' of the manual for more information about this function.
#'
#' @param directories a character vector of file paths to directories containing
#' the output of one or more calls to Cell Ranger count. Each directory should
#' contain the files `matrix.mtx.gz` and `features.tsv.gz` (and optionally
#' `barcodes.tsv.gz`).
#' @param moi a string indicating the MOI of the dataset, either "low" or
#' "high".
#' @param grna_target_data_frame a data frame containing columns `grna_id` and
#' `grna_target` mapping each individual gRNA to its target. Non-targeting gRNAs
#' should be assigned a label of "non-targeting". Optionally,
#' `grna_target_data_frame` can contain columns `chr`, `start`, and `end`,
#' giving the chromosome, start coordinate, and end coordiante, respectively, of
#' each gRNA. Additionally, `grna_target_data_frame` can contain the column
#' `vector_id` specifying the vector to which a given gRNA belongs.
#' See [import_data()] for guide ID requirements and vector counts.
#' @param extra_covariates (optional) a data frame containing extra covariates
#' (e.g., batch, biological replicate) beyond those that `sceptre` can compute.
#' If row names are supplied and cell barcodes are retained, the row names must
#' match the retained (and, for multiple directories, batch-prefixed) cell IDs.
#' @inheritParams import_data
#' @param use_ondisc (optional; default `FALSE`) a logical indicating whether to
#' store the expression data in a disk-backed `ondisc` matrix (`TRUE`) or an
#' in-memory sparse matrix (`FALSE`).
#' @param directory_to_write (optional) a string indicating the directory in
#' which to write the backing `.odm` files (must be specified if `use_ondisc` is
#' set to `TRUE`).
#'
#' @return an initialized `sceptre_object`
#' @export
#' @examples
#' data(grna_target_data_frame_highmoi)
#' directories <- paste0(
#'   system.file("extdata", package = "sceptre"),
#'   "/highmoi_example/gem_group_", c(1, 2)
#' )
#'
#' # 1. create a standard sceptre_object from Cell Ranger output
#' sceptre_object <- import_data_from_cellranger(
#'   directories = directories,
#'   moi = "high",
#'   grna_target_data_frame = grna_target_data_frame_highmoi,
#' )
#'
#' # 2. create an ondisc-backed sceptre_object from Cell Ranger output
#' sceptre_object <- import_data_from_cellranger(
#'   directories = directories,
#'   moi = "high",
#'   grna_target_data_frame = grna_target_data_frame_highmoi,
#'   use_ondisc = TRUE,
#'   directory_to_write = tempdir()
#' )
import_data_from_cellranger <- function(
    directories,
    moi,
    grna_target_data_frame,
    extra_covariates = data.frame(),
    use_ondisc = FALSE,
    directory_to_write = NULL,
    metadata = list()
) {
    check_screen_metadata(metadata)
    sceptre_object <- if (!use_ondisc) {
        import_data_from_cellranger_memory(
            directories,
            moi,
            grna_target_data_frame,
            extra_covariates
        )
    } else {
        import_data_from_cellranger_use_ondisc(
            directories,
            moi,
            grna_target_data_frame,
            extra_covariates,
            directory_to_write
        )
    }
    S4Vectors::metadata(sceptre_object@data) <- metadata
    sceptre_object
}

read_cellranger_features <- function(path) {
    data.table::fread(
        file = path,
        colClasses = c("character", "character", "character"),
        col.names = c("feature_id", "feature_name", "modality"),
        header = FALSE
    )
}


# 1. memory
import_data_from_cellranger_memory <- function(
    directories,
    moi,
    grna_target_data_frame,
    extra_covariates
) {
    # 1. check that directories exist
    for (curr_directory in directories) {
        if (!dir.exists(curr_directory)) {
            stop("The directory ", curr_directory, " does not exist.")
        }
    }

    # 2. create the vector of matrix, features, and barcode files
    input_files <- lapply(X = directories, function(curr_directory) {
        fs <- list.files(curr_directory)
        grep_strs <- c("*features.tsv($|.gz)", "*matrix.mtx($|.gz)")
        out <- vapply(
            grep_strs,
            function(grep_str) {
                file_names <- grep(pattern = grep_str, x = fs, value = TRUE)
                if (length(file_names) >= 2L) {
                    stop(
                        "There are multiple ",
                        grep_str,
                        " files within the directory ",
                        curr_directory,
                        "."
                    )
                }
                if (length(file_names) == 0L) {
                    stop(
                        "The directory ",
                        curr_directory,
                        " contains zero ",
                        grep_str,
                        " files."
                    )
                }
                return(paste0(curr_directory, "/", file_names))
            },
            FUN.VALUE = character(1)
        ) |>
            stats::setNames(c("features", "matrix"))
        barcode_file_names <- grep(
            pattern = "^barcodes\\.tsv(\\.gz)?$",
            x = fs,
            value = TRUE
        )
        if (length(barcode_file_names) >= 2L) {
            stop(
                "There are multiple barcode files within the directory ",
                curr_directory,
                "."
            )
        }
        barcode_fp <- if (length(barcode_file_names) == 1L) {
            file.path(curr_directory, barcode_file_names)
        } else {
            NA_character_
        }
        c(out, barcodes = barcode_fp)
    }) |>
        stats::setNames(NULL)

    # 3. obtain the barcodes, features, and matrix fp vectors
    feature_fps <- vapply(
        X = input_files,
        FUN = function(i) i[["features"]],
        FUN.VALUE = character(1)
    )
    matrix_fps <- vapply(
        X = input_files,
        FUN = function(i) i[["matrix"]],
        FUN.VALUE = character(1)
    )
    barcode_fps <- vapply(
        X = input_files,
        FUN = function(i) i[["barcodes"]],
        FUN.VALUE = character(1)
    )
    barcode_files_present <- !is.na(barcode_fps)
    if (any(barcode_files_present) && !all(barcode_files_present)) {
        missing_directories <- directories[!barcode_files_present]
        stop(
            "Barcode files must either be present in every input directory ",
            "or absent from every input directory. No barcode file was found ",
            "in: ",
            paste(missing_directories, collapse = ", "),
            "."
        )
    }
    retain_cell_barcodes <- all(barcode_files_present)
    cell_barcodes <- if (retain_cell_barcodes) {
        vector(mode = "list", length = length(directories))
    } else {
        NULL
    }

    # 4. obtain the feature data frame; determine the ids of each feature
    feature_df <- read_cellranger_features(feature_fps[1])
    if (!("CRISPR Guide Capture" %in% feature_df$modality)) {
        stop(
            "The features.tsv file should contain the modality `CRISPR Guide Capture`."
        )
    }
    modalities <- unique(feature_df$modality)
    modalities <- modalities |> stats::setNames(modalities)
    modality_idxs <- lapply(modalities, function(modality) {
        which(feature_df$modality == modality)
    })

    # 5. loop over directories, loading the matrix corresponding to each
    out_list <- vector(mode = "list", length = length(directories))
    n_cells_per_matrix <- vector(mode = "integer", length = length(directories))
    for (i in seq_along(directories)) {
        message("Processing directory ", i, ".")
        # check that the features df matches
        features_fp <- feature_fps[i]
        curr_feature_df <- read_cellranger_features(features_fp)
        if (!isTRUE(all.equal(feature_df, curr_feature_df))) {
            stop("The features.tsv files must match across directories.")
        }

        # process the matrix
        mat <- read_mtx(path.expand(matrix_fps[i]), transpose = FALSE)
        if (nrow(mat) != nrow(feature_df)) {
            stop(
                "The matrix file in directory ",
                directories[i],
                " has ",
                nrow(mat),
                " rows, but its features.tsv file has ",
                nrow(feature_df),
                "."
            )
        }
        n_cells_per_matrix[i] <- ncol(mat)
        if (retain_cell_barcodes) {
            curr_barcodes <- data.table::fread(
                file = barcode_fps[i],
                header = FALSE,
                colClasses = "character",
                showProgress = FALSE
            )
            if (ncol(curr_barcodes) != 1L) {
                stop(
                    "The barcode file in directory ",
                    directories[i],
                    " must contain exactly one column."
                )
            }
            curr_barcodes <- curr_barcodes[[1L]]
            if (length(curr_barcodes) != ncol(mat)) {
                barcode_label <- if (length(curr_barcodes) == 1L) {
                    "barcode"
                } else {
                    "barcodes"
                }
                stop(
                    "The barcode file in directory ",
                    directories[i],
                    " contains ",
                    length(curr_barcodes),
                    " ",
                    barcode_label,
                    ", but its matrix contains ",
                    ncol(mat),
                    " cells."
                )
            }
            if (anyDuplicated(curr_barcodes)) {
                stop(
                    "The barcode file in directory ",
                    directories[i],
                    " contains duplicate cell barcodes."
                )
            }
            cell_barcodes[[i]] <- curr_barcodes
        }
        # split the rows by feature type; the features of a type need not be
        # contiguous in features.tsv
        subsetted_mats <- lapply(modality_idxs, function(idxs) {
            mat[idxs, , drop = FALSE]
        })
        rm(mat)
        gc() |> invisible()
        out_list[[i]] <- subsetted_mats
        message(crayon::green(" \u2713"))
    }

    # 6. combine the matrices via do.call cbind
    message("Combining matrices across directories.")
    out_mats <- lapply(modalities, function(modality) {
        l <- lapply(out_list, function(mat) mat[[modality]])
        combined_mat <- do.call(what = "cbind", args = l)
        return(combined_mat)
    })
    rm(out_list)
    gc() |> invisible()
    message(crayon::green(" \u2713"))

    # 7. collect metadata pieces
    cell_ids <- if (retain_cell_barcodes) {
        unlist(cell_barcodes, use.names = FALSE)
    } else {
        NULL
    }
    if (!is.null(cell_ids) && length(directories) >= 2L) {
        cell_ids <- unlist(
            Map(
                function(barcodes, batch_id) {
                    paste0("b", batch_id, "_", barcodes)
                },
                cell_barcodes,
                seq_along(cell_barcodes)
            ),
            use.names = FALSE
        )
    }
    for (modality in modalities) {
        rownames(out_mats[[modality]]) <- feature_df$feature_id[modality_idxs[[
            modality
        ]]]
        if (retain_cell_barcodes) {
            colnames(out_mats[[modality]]) <- cell_ids
        }
    }
    gene_names <- feature_df$feature_name[modality_idxs[["Gene Expression"]]]

    # 8. set up the extra covariates
    batch <- if (length(directories) >= 2L) {
        rep(paste0("b", seq_along(n_cells_per_matrix)), n_cells_per_matrix) |>
            factor()
    } else {
        NULL
    }
    if (nrow(extra_covariates) == 0L) {
        extra_covariates <- data.frame(batch = batch)
    } else {
        extra_covariates$batch <- batch
    }

    # 9. initialize the sceptre object
    message("Creating the sceptre object.")
    sceptre_object <- import_data_memory(
        response_matrix = out_mats[["Gene Expression"]],
        grna_matrix = out_mats[["CRISPR Guide Capture"]],
        grna_target_data_frame = grna_target_data_frame,
        moi = moi,
        extra_covariates = extra_covariates,
        response_names = gene_names
    )
    gc() |> invisible()
    message(crayon::green(" \u2713"))
    return(sceptre_object)
}


# 2. disk
import_data_from_cellranger_use_ondisc <- function(
    directories,
    moi,
    grna_target_data_frame,
    extra_covariates,
    directory_to_write
) {
    # 1. Validate the target table before ondisc creates any files.
    # If vector_id is supplied, collapse the table to one row per vector.
    targets <- analysis_targets(grna_target_data_frame)
    directory_to_write <- prepare_directory_to_write(directory_to_write)

    # With the vector mapping, ondisc saves only the sum for each vector.
    # We can't recover individual guide counts from those sums, so we
    # pass NULL to preserve the raw counts for each guide.
    out <- ondisc::create_odm_from_cellranger(
        directories_to_load = directories,
        directory_to_write = directory_to_write,
        write_cellwise_covariates = FALSE,
        grna_target_data_frame = NULL
    )

    # 2. Check that the listed guides occur in the imported matrix and
    # that the response and guide matrices describe the same cells.
    check_import_data_inputs(
        out$gene,
        out$grna,
        grna_target_data_frame,
        moi,
        extra_covariates
    ) |>
        invisible()

    # 3. With vector_id, sum the guide counts for each vector in each cell.
    guide_data <- prepare_guides(out$grna, grna_target_data_frame, targets)
    covariate_df <- out$cellwise_covariates
    if (!is.null(guide_data$vector_counts)) {
        # ondisc counted individual guides. Recompute the cell covariates
        # and the inputs to maximum assignment using the vector sums.
        summaries <- compute_grna_covariates(guide_data$vector_counts)
        covariate_df[, names(summaries)] <- summaries
    }
    colnames(covariate_df) <- gsub(
        pattern = "gene",
        replacement = "response",
        fixed = TRUE,
        x = colnames(covariate_df)
    )
    if (nrow(extra_covariates) >= 1L) {
        covariate_df <- cbind(extra_covariates, covariate_df)
    }

    # ondisc returns gene IDs but drops the symbols in features.tsv.
    # Recover them in the same row order as the gene counts.
    path <- list.files(directories[1L], "features[.]tsv([.]gz)?$", full.names = TRUE)
    features <- read_cellranger_features(path)
    genes <- features[features$modality == "Gene Expression", ]
    gene_names <- genes$feature_name[match(rownames(out$gene), genes$feature_id)]

    # 4. initialize the sceptre_object
    sceptre_object <- init_sceptre_object(
        response_matrix = out$gene,
        grna_matrix = out$grna,
        covariate_data_frame = covariate_df,
        moi = moi,
        grna_target_data_frame = targets,
        response_names = gene_names,
        guide_data = guide_data
    )

    # 5. add integer id
    sceptre_object@integer_id <- out$gene@integer_id
    return(sceptre_object)
}


#######
# PARSE
#######
#' Import data from Parse (experimental)
#'
#' `import_data_from_parse()` imports data from the output of the Parse count
#' matrix generation program. See
#' \href{https://timothy-barry.github.io/sceptre-book/import-data.html#import-from-the-parse-program-experimental}{Chapter 1 of the manual}
#' for more information about this function.
#'
#' `import_data_from_parse()` is experimental, and the API of this function is
#' subject to change. We expect the API to solidify as we learn more about the
#' Parse platform and the structure of the Parse count matrix generation program
#' output.
#'
#' A malformed matrix file (for example, one with an entry outside the
#' dimensions declared in its header), or one that lists the same
#' (cell, feature) entry more than once, is an error.
#'
#' The example data shipped with the package (used in the examples below) are a small subset of Parse Biosciences' "Technical Performance of CRISPR Detect in Cell Lines" demo dataset, used under the Creative Commons Attribution 4.0 International (CC BY 4.0) license, with attribution to Parse Biosciences. See \url{https://www.parsebiosciences.com/datasets/technical-performance-of-crispr-detect-in-cell-lines/}.
#'
#' @inheritParams import_data
#' @param gene_mat_fp file path to the gene `count_matrix.mtx` file.
#' @param grna_mat_fp file path to the gRNA `count_matrix.mtx` file.
#' @param all_genes_fp file path to the `all_genes.csv` file containing the gene
#' IDs.
#' @param all_grnas_fp file path to the `all_guides.csv` file containing the
#' gRNA IDs. The gRNA IDs are assumed to be in the second column (i.e., the
#' "gene_name" column) of this file.
#' @param moi a string indicating the MOI of the dataset, either "low" or
#' "high".
#' @param grna_target_data_frame a data frame containing columns `grna_id` and
#' `grna_target` mapping each individual gRNA to its target. Non-targeting gRNAs
#' should be assigned a label of "non-targeting". Optionally,
#' `grna_target_data_frame` can contain columns `chr`, `start`, and `end`,
#' giving the chromosome, start coordinate, and end coordiante, respectively, of
#' each gRNA. Additionally, `grna_target_data_frame` can contain the column
#' `vector_id` specifying the vector to which a given gRNA belongs.
#' See [import_data()] for guide ID requirements and vector counts.
#' @param extra_covariates (optional) a data frame containing extra covariates
#' (e.g., batch, biological replicate) beyond those that `sceptre` can compute.
#'
#' @return an initialized `sceptre_object`
#' @export
#'
#' @examples
#' directory <- paste0(
#'   system.file("extdata", package = "sceptre"),
#'   "/parse_example/"
#' )
#' gene_mat_fp <- paste0(directory, "gene_mat.mtx")
#' grna_mat_fp <- paste0(directory, "grna_mat.mtx")
#' all_genes_fp <- paste0(directory, "all_genes.csv")
#' all_grnas_fp <- paste0(directory, "all_grnas.csv")
#' grna_target_data_frame <- data.frame(
#'   grna_id = c("guide_A", "guide_B", "guide_C"),
#'   grna_target = c("target-A", "target-B", "non-targeting")
#' )
#' sceptre_object <- import_data_from_parse(
#'   gene_mat_fp = gene_mat_fp,
#'   grna_mat_fp = grna_mat_fp,
#'   all_genes_fp = all_genes_fp,
#'   all_grnas_fp = all_grnas_fp,
#'   moi = "low",
#'   grna_target_data_frame = grna_target_data_frame
#' )
import_data_from_parse <- function(
    gene_mat_fp,
    grna_mat_fp,
    all_genes_fp,
    all_grnas_fp,
    moi,
    grna_target_data_frame,
    extra_covariates = data.frame(),
    metadata = list()
) {
    check_screen_metadata(metadata)
    # 1. check that files exist
    fps <- c(
        gene_mat_fp = gene_mat_fp,
        grna_mat_fp = grna_mat_fp,
        all_genes_fp = all_genes_fp,
        all_grnas_fp = all_grnas_fp
    )
    for (fp_name in names(fps)) {
        fp <- fps[[fp_name]]
        if (!file.exists(fp)) {
            stop(
                "File ",
                fp,
                " does not exist. Set `",
                fp_name,
                "` to a different value."
            )
        }
    }

    # 2. load the gene.mtx and grna.mtx data; Parse writes cells in rows
    gene_mat <- read_mtx(path.expand(gene_mat_fp), transpose = TRUE)
    grna_mat <- read_mtx(path.expand(grna_mat_fp), transpose = TRUE)

    # 3. load the gene ids; update rownames of gene mat
    gene_feature_df <- data.table::fread(
        file = all_genes_fp,
        colClasses = c("character", "character", "character"),
        col.names = c("feature_id", "feature_name", "genome"),
        header = TRUE
    )
    rownames(gene_mat) <- gene_feature_df$feature_id[seq(1L, nrow(gene_mat))]
    gene_names <- gene_feature_df$feature_name[seq(1L, nrow(gene_mat))]

    # 4. load the grna ids; update rownames of grna mat
    grna_feature_df <- data.table::fread(
        file = all_grnas_fp,
        colClasses = c("character", "character", "character"),
        col.names = c("feature_id", "feature_name", "genome"),
        header = TRUE
    )
    rownames(grna_mat) <- grna_feature_df$feature_name

    # 5. create the sceptre_object
    sceptre_object <- import_data_memory(
        response_matrix = gene_mat,
        grna_matrix = grna_mat,
        grna_target_data_frame = grna_target_data_frame,
        moi = moi,
        extra_covariates = extra_covariates,
        response_names = gene_names
    )
    S4Vectors::metadata(sceptre_object@data) <- metadata
    return(sceptre_object)
}


##################
# HELPER FUNCTIONS
##################

# Check the names before a disk-backed import creates files.
check_screen_metadata <- function(metadata) {
    if (!is.list(metadata) || is.data.frame(metadata)) {
        stop("`metadata` must be a named list.")
    }
    if (length(metadata) == 0L) {
        return(invisible(NULL))
    }
    fields <- names(metadata)
    if (
        is.null(fields) || anyNA(fields) ||
            any(!nzchar(trimws(fields))) || anyDuplicated(fields)
    ) {
        stop("Give each entry in `metadata` a unique, nonblank name.")
    }
}


init_sceptre_object <- function(
    response_matrix,
    grna_matrix,
    covariate_data_frame,
    moi,
    grna_target_data_frame,
    response_names,
    guide_data
) {
    # create sceptre_object
    sceptre_object <- methods::new("sceptre_object")

    # Maximum assignment uses the top guide or vector in each cell and
    # its share of the UMIs. Keep those two fields out of the model.
    sceptre_object@import_grna_assignment_info <- list(
        max_grna = covariate_data_frame$grna_feature_w_max_expression,
        max_grna_frac_umis = covariate_data_frame$grna_frac_umis_max_feature
    )
    covariate_data_frame$grna_feature_w_max_expression <- covariate_data_frame$grna_frac_umis_max_feature <- NULL

    sceptre_object@data <- new_screen(
        response_matrix, grna_matrix, covariate_data_frame, guide_data
    )
    # Omit gene_name when the caller supplied only response IDs. SCE
    # import then uses those IDs to identify mitochondrial genes.
    if (!identical(response_names, NA_character_)) {
        SummarizedExperiment::rowData(sceptre_object@data)$gene_name <- response_names
    }
    sceptre_object@low_moi <- (moi == "low")
    sceptre_object@covariate_names <- sort(colnames(covariate_data_frame))
    sceptre_object@grna_target_data_frame <- grna_target_data_frame |>
        dplyr::mutate(
            grna_id = as.character(grna_id),
            grna_target = as.character(grna_target)
        )
    # 5. initialize flags
    sceptre_object@elements_to_analyze <- NA_character_
    sceptre_object@nf_pipeline <- FALSE
    sceptre_object@nuclear <- FALSE
    sceptre_object@last_function_called <- "import_data"
    sceptre_object@functs_called <- c(
        import_data = TRUE,
        set_analysis_parameters = FALSE,
        assign_grnas = FALSE,
        run_qc = FALSE,
        run_calibration_check = FALSE,
        run_power_check = FALSE,
        run_discovery_analysis = FALSE
    )
    return(sceptre_object)
}


write_matrices_to_disk <- function(
    response_matrix,
    grna_matrix,
    directory_to_write,
    integer_id
) {
    directory_to_write <- prepare_directory_to_write(directory_to_write)
    response_matrix <- ondisc:::create_odm_from_r_matrix_internal(
        mat = response_matrix,
        file_to_write = file.path(directory_to_write, "response.odm"),
        integer_id = integer_id
    )
    grna_matrix <- ondisc:::create_odm_from_r_matrix_internal(
        mat = grna_matrix,
        file_to_write = file.path(directory_to_write, "grna.odm"),
        integer_id = integer_id
    )
    return(list(response_matrix = response_matrix, grna_matrix = grna_matrix))
}


prepare_directory_to_write <- function(directory_to_write) {
    if (is.null(directory_to_write)) {
        stop("`directory_to_write` must be supplied.")
    }
    if (
        !(is.character(directory_to_write) &&
            length(directory_to_write) == 1L &&
            !is.na(directory_to_write))
    ) {
        stop("`directory_to_write` must be a single file path.")
    }
    directory_to_write <- path.expand(directory_to_write)
    if (!dir.exists(directory_to_write)) {
        dir.create(directory_to_write, recursive = TRUE)
    }
    directory_to_write <- normalizePath(
        directory_to_write,
        winslash = "/",
        mustWork = TRUE
    )
    check_path_has_no_tilde(directory_to_write, "`directory_to_write`")
    return(directory_to_write)
}


check_path_has_no_tilde <- function(file_path, arg_name) {
    if (grepl("~", file_path, fixed = TRUE)) {
        stop(
            arg_name,
            " resolves to '",
            file_path,
            "', which contains a '~' character ",
            "inside a directory or file name. HDF5 misinterprets embedded tildes as ",
            "user-home expansion and produces a corrupted path. Please choose a path ",
            "where no directory or file name contains '~' (a leading '~/' is fine - ",
            "it is expanded before this check).",
            call. = FALSE
        )
    }
    return(NULL)
}


process_covariates_and_matrices <- function(
    response_matrix,
    grna_matrix,
    grna_target_data_frame,
    extra_covariates,
    response_names
) {
    # Validate the target table. If vector_id is supplied, return one
    # row per vector instead of one row per guide.
    targets <- analysis_targets(grna_target_data_frame)

    # Store counts by row so we can read one guide at a time.
    grna_matrix <- set_matrix_accessibility(
        grna_matrix,
        make_row_accessible = TRUE
    )

    # Keep guide annotations in count matrix order, even for vector analyses.
    guide_data <- prepare_guides(
        grna_matrix, grna_target_data_frame, targets
    )

    # Count two detected guides on the same vector as one detected vector.
    vector_counts <- guide_data$vector_counts
    covariate_data_frame <- auto_compute_cell_covariates(
        response_matrix = response_matrix,
        grna_matrix = if (is.null(vector_counts)) grna_matrix else vector_counts,
        extra_covariates = extra_covariates,
        response_names = if (identical(response_names, NA_character_)) {
            rownames(response_matrix)
        } else {
            response_names
        }
    )
    response_matrix <- set_matrix_accessibility(
        response_matrix,
        make_row_accessible = TRUE
    )
    return(list(
        covariate_data_frame = covariate_data_frame,
        response_matrix = response_matrix,
        grna_matrix = grna_matrix,
        targets = targets,
        guide_data = guide_data
    ))
}
