# Read a Perturb-seq 0.1 screen into memory. The file describes the
# measurements, so the caller chooses which modality to analyze when
# there is more than one choice besides grna.
read_screen <- function(file, main_modality = NULL) {
    # MultiAssayExperiment converts MuData's character assay names to a
    # factor when constructing its sample map. Keep other warnings visible.
    sample_warning <- "sampleMap[['assay']] coerced with as.factor()"
    data <- withCallingHandlers(
        MuData::readH5MU(file),
        warning = function(w) {
            if (identical(conditionMessage(w), sample_warning)) {
                invokeRestart("muffleWarning")
            }
        }
    )
    metadata <- screen_file_metadata(S4Vectors::metadata(data), writing = FALSE)
    candidates <- setdiff(names(data), "grna")
    if (!"grna" %in% names(data) || !length(candidates)) {
        stop("A screen needs grna and at least one other modality.")
    }
    if (is.null(main_modality) && length(candidates) == 1L) {
        main_modality <- candidates
    }
    if (length(main_modality) != 1L || !main_modality %in% candidates) {
        stop(
            "Choose `main_modality` from ",
            paste(candidates, collapse = ", "),
            "."
        )
    }

    # MuData returns a MultiAssayExperiment. Check alignment before the
    # SingleCellExperiment gives every experiment the same cell names.
    shared <- SummarizedExperiment::colData(data)
    cells <- rownames(shared)
    check_file_ids(cells, "cell")
    for (name in names(data)) {
        check_file_ids(rownames(data[[name]]), name)
        if (!identical(colnames(data[[name]]), cells)) {
            stop(
                "The cells in ",
                name,
                " must match the shared cell IDs in order."
            )
        }
    }
    screen_guide_table(data[["grna"]], metadata)

    # Import treats every column of colData as a user covariate.
    # Leave out the summaries it recomputes and prefix the remaining
    # measurements so we can return them to the right modality on write.
    main <- data[[main_modality]]
    measurements <- SummarizedExperiment::colData(main)
    mito <- measurements[["p_mito"]]
    summaries <- c("n_umis", "n_nonzero", "p_mito")
    measurements <- measurements[setdiff(names(measurements), summaries)]
    if (ncol(measurements)) {
        names(measurements) <- paste0(main_modality, "_", names(measurements))
        shared <- cbind(shared, measurements)
    }
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = SummarizedExperiment::assay(main, 1L)),
        rowData = SummarizedExperiment::rowData(main),
        colData = shared,
        metadata = metadata
    )
    # A file can report mitochondrial fractions without identifying the
    # genes used to compute them. Keep them for copies in int_colData,
    # which follows cell subsets but stays out of the model.
    if (!is.null(mito)) {
        SingleCellExperiment::int_colData(sce)$sceptre <-
            S4Vectors::DataFrame(p_mito = mito)
    }
    SingleCellExperiment::mainExpName(sce) <- main_modality
    for (name in setdiff(names(data), main_modality)) {
        experiment <- data[[name]]
        SummarizedExperiment::assayNames(experiment)[1L] <- "counts"
        SingleCellExperiment::altExp(sce, name) <- experiment
    }
    sce
}


# Write the measurements in a sceptre screen. The vector sums, settings
# and results belong to an analysis and can change between analyses.
write_screen <- function(sce, file) {
    if (file.exists(file)) {
        stop("A screen already exists at ", file, ".")
    }
    main <- SingleCellExperiment::mainExpName(sce)
    if (is.null(main)) {
        main <- "rna"
    }
    # Check each assay's cell order before altExps() gives every
    # experiment the screen's cell names.
    sce_cell_ids(sce, SingleCellExperiment::altExps(sce, withDimnames = FALSE))
    experiments <- as.list(SingleCellExperiment::altExps(sce))
    if (!"grna" %in% names(experiments)) {
        stop("Supply the grna experiment.")
    }
    # Import adds grna_n_umis to colData and reserves vector for the
    # sums. A screen read directly from a file has no such column and
    # may have a measured modality named vector. Keep it when copying.
    shared <- SummarizedExperiment::colData(sce)
    vector_ids <- NULL
    if ("grna_n_umis" %in% names(shared)) {
        vector_ids <- rownames(experiments[["vector"]])
        experiments$vector <- NULL
        mito <- shared[["response_p_mito"]]
        shared <- shared[setdiff(names(shared), reserved_covariate_names)]
    } else {
        mito <- SingleCellExperiment::int_colData(sce)$sceptre$p_mito
    }
    experiments <- c(stats::setNames(list(sce), main), experiments)
    modalities <- names(experiments)
    if (
        anyDuplicated(modalities) ||
            !all(grepl("^[A-Za-z][A-Za-z0-9_]*$", modalities))
    ) {
        stop(
            "Supply distinct modality names starting with a letter and containing only letters, digits and underscores."
        )
    }
    metadata <- screen_file_metadata(S4Vectors::metadata(sce), writing = TRUE)
    guides <- screen_guide_table(experiments[["grna"]], metadata)
    # Maximum assignment breaks ties in vector order. Store that order
    # as category levels so the file can keep the original guide rows.
    if (!is.null(vector_ids)) {
        if (!setequal(guides$vector_id, vector_ids)) {
            stop("The guide annotations and vector counts list different vectors.")
        }
        guides$vector_id <- factor(guides$vector_id, levels = vector_ids)
    }
    cells <- colnames(sce)
    check_file_ids(cells, "cell")

    # Batch and donor describe the cell. A measurement such as rna_score
    # belongs to the RNA experiment and is stored there as score.
    in_main <- startsWith(names(shared), paste0(main, "_"))
    measurements <- shared[in_main]
    if (ncol(measurements)) {
        names(measurements) <- substring(names(measurements), nchar(main) + 2L)
    }
    if (any(names(measurements) %in% c("n_umis", "n_nonzero", "p_mito"))) {
        stop(
            "Rename the cell annotation that conflicts with a count summary for ",
            main,
            "."
        )
    }
    if (!is.null(mito)) {
        measurements$p_mito <- mito
    }
    shared <- shared[!in_main]
    for (name in modalities) {
        if (any(startsWith(names(shared), paste0(name, "_")))) {
            stop("Shared cell columns cannot start with ", name, "_.")
        }
    }

    # Prepare and validate every modality before opening the destination.
    counts <- tables <- list()
    for (name in modalities) {
        experiment <- experiments[[name]]
        matrix <- screen_sparse_counts(experiment, name)
        counts[[name]] <- matrix
        features <- if (name == "grna") {
            guides
        } else {
            SummarizedExperiment::rowData(experiment)
        }
        obs <- if (name == main) {
            measurements
        } else {
            SummarizedExperiment::colData(experiment)
        }
        # In a vector analysis the in-memory grna_n_nonzero counts vectors.
        # The file always counts individual guides, including those on the same vector.
        obs$n_umis <- as.numeric(Matrix::colSums(matrix))
        obs$n_nonzero <- tabulate(matrix@j + 1L, nbins = ncol(matrix))

        # Let MuData write the tables and the sparse layout with no values.
        # Writing the full matrix here would leave a second copy of the
        # counts in the file when we replace MuData's doubles with integers.
        empty <- Matrix::sparseMatrix(
            i = integer(),
            j = integer(),
            x = numeric(),
            dims = dim(matrix),
            dimnames = dimnames(matrix),
            repr = "R"
        )
        tables[[name]] <- SingleCellExperiment::SingleCellExperiment(
            assays = list(counts = empty),
            rowData = screen_columns(features, cells = FALSE),
            colData = screen_columns(obs)
        )
    }
    data <- MultiAssayExperiment::MultiAssayExperiment(
        tables,
        colData = screen_columns(shared),
        metadata = metadata
    )

    # Publish only a complete file. Keep the temporary file on the same
    # filesystem so the final move does not copy the count matrices.
    path <- tempfile(tmpdir = dirname(file), fileext = ".h5mu")
    on.exit(unlink(path), add = TRUE)
    MuData::writeH5MU(data, path)
    for (name in modalities) {
        write_screen_counts(path, name, counts[[name]])
    }
    if (file.exists(file) || !file.rename(path, file)) {
        stop("Could not save the screen at ", file, ".")
    }
    invisible(file)
}


# The file format defines these experiment-level fields. A new screen
# gets a random ID. A copy keeps its ID so analyses can refer to it.
screen_file_metadata <- function(metadata, writing) {
    if (writing) {
        metadata$data_format <- "0.1"
        if (is.null(metadata$dataset_id)) {
            metadata$dataset_id <- uuid::UUIDgenerate()
        }
    }
    fields <- c(
        "data_format",
        "dataset_id",
        "genome_build",
        "organism",
        "perturbation_type",
        "title",
        "source"
    )
    metadata <- metadata[intersect(fields, names(metadata))]
    for (field in names(metadata)) {
        value <- as.vector(metadata[[field]])
        if (!is.character(value) || length(value) != 1L || is.na(value)) {
            stop("Supply one string for ", field, ".")
        }
        # MuData otherwise encodes a length-one vector as an array.
        if (writing) {
            attr(value, "encoding-scalar") <- TRUE
        }
        metadata[[field]] <- value
    }
    if (
        is.null(metadata$data_format) ||
            !grepl("^0[.][0-9]+$", metadata$data_format)
    ) {
        stop("Missing or unsupported data_format.")
    }
    if (is.null(metadata$dataset_id) || !nzchar(trimws(metadata$dataset_id))) {
        stop("Supply a nonempty dataset_id.")
    }
    types <- c("CRISPRko", "CRISPRi", "CRISPRa", "CRISPRbe", "CRISPRkd")
    if (
        !is.null(metadata$perturbation_type) &&
            !metadata$perturbation_type %in% types
    ) {
        stop("Unknown perturbation_type.")
    }
    metadata
}


# Validate targets in the original guide table. Keep other annotations
# such as spacers and control types, even if sceptre does not use them.
screen_guide_table <- function(guides, metadata) {
    targets <- sce_targets(guides)
    annotations <- SummarizedExperiment::rowData(guides)
    annotations$grna_group <- NULL
    annotations$grna_target <- targets$grna_target
    if (!is.null(targets$vector_id)) {
        vector_target_map(targets)
        annotations$vector_id <- targets$vector_id
    }
    if (!is.null(targets$chr)) {
        if (
            any(!is.na(targets$chr)) &&
                (is.null(metadata$genome_build) ||
                    !nzchar(trimws(metadata$genome_build)))
        ) {
            stop("Supply genome_build when guides have target coordinates.")
        }
        # Matrix imports use chr, start and end. The file explicitly
        # identifies these as coordinates of the target.
        annotations$chr <- annotations$start <- annotations$end <- NULL
        annotations$target_chr <- targets$chr
        annotations$target_start <- targets$start
        annotations$target_end <- targets$end
    }
    type <- sce_annotation(annotations, "grna_type")
    if (!is.null(type)) {
        allowed <- c(
            "targeting",
            "non-targeting",
            "safe-targeting",
            "negative control"
        )
        control <- targets$grna_target == "non-targeting"
        if (!all(type %in% allowed) || any((type != "targeting") != control)) {
            stop("Check grna_type and grna_target for each guide.")
        }
    }
    annotations
}


check_file_ids <- function(ids, label) {
    if (
        is.null(ids) ||
            anyNA(ids) ||
            any(!nzchar(ids)) ||
            anyDuplicated(ids) ||
            any(grepl("\n", ids, fixed = TRUE))
    ) {
        stop("Supply unique, nonempty ", label, " IDs without line breaks.")
    }
}


# Cell tables store text as categories. Feature tables can also store
# plain text unless a value is missing. Only floating-point numbers and
# categories can encode missing values in the file.
screen_columns <- function(data, cells = TRUE) {
    if (
        anyDuplicated(names(data)) ||
            (cells && any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", names(data))))
    ) {
        stop("Check the column names in the screen annotations.")
    }
    for (name in names(data)) {
        x <- data[[name]]
        if (methods::is(x, "Rle")) {
            x <- as.vector(x)
        }
        supported <- is.numeric(x) ||
            is.factor(x) ||
            is.logical(x) ||
            is.character(x)
        if (!is.null(dim(x)) || !supported) {
            stop("Unsupported annotation column: ", name)
        }
        if (is.logical(x)) {
            x <- factor(x, levels = c(FALSE, TRUE))
        } else if (is.character(x) && (cells || anyNA(x))) {
            x <- factor(x)
        } else if (is.integer(x) && !is.factor(x) && anyNA(x)) {
            x <- as.double(x)
        }
        data[[name]] <- x
    }
    data
}


# Each row in R holds one feature. The same sparse arrays describe one
# column per feature in the transposed, cells-by-features H5MU matrix.
screen_sparse_counts <- function(experiment, name) {
    counts <- sce_counts(experiment, name)
    check_file_ids(rownames(counts), name)
    if (is.matrix(counts)) {
        counts <- Matrix::Matrix(counts, sparse = TRUE)
    }
    # sceptre already stores counts by feature. Avoid copying a large
    # matrix unless its layout needs changing or it stores explicit zeros.
    if (!methods::is(counts, "dgRMatrix") || any(counts@x == 0, na.rm = TRUE)) {
        counts <- Matrix::drop0(methods::as(counts, "generalMatrix"))
        counts <- methods::as(counts, "RsparseMatrix")
    }
    values <- counts@x
    if (
        anyNA(values) ||
            any(values < 0) ||
            any(values > .Machine$integer.max) ||
            any(values != trunc(values))
    ) {
        stop(
            "Supply nonnegative whole-number counts within the 32-bit integer range for ",
            name,
            "."
        )
    }
    counts
}


# In-memory Matrix indices already fit in 32 bits. The screen format
# requires signed 32-bit counts too, whereas MuData writes doubles.
write_screen_counts <- function(file, name, counts) {
    group <- paste0("mod/", name, "/X/")
    put <- function(field, values) {
        path <- paste0(group, field)
        rhdf5::h5delete(file, path)
        rhdf5::h5createDataset(
            file,
            path,
            dims = length(values),
            H5type = "H5T_STD_I32LE",
            chunk = NULL,
            level = 0
        )
        rhdf5::h5write(values, file, path)
    }
    put("data", as.integer(counts@x))
    put("indices", counts@j)
    put("indptr", counts@p)
}
