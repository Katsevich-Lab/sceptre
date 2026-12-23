test_that("different guide annotations give one target span and count per vector", {
    # The two entries for g1 in cell 1 are valid matrix coordinates.
    guides <- Matrix::sparseMatrix(
        i = c(1, 1, 2, 3), j = c(1, 1, 1, 2), x = c(1, 2, 4, 5),
        dimnames = list(c("g1", "g2", "g3"), c("c1", "c2")), repr = "T"
    )
    response <- matrix(1:4, 2, dimnames = list(c("r1", "r2"), colnames(guides)))
    targets <- data.frame(
        grna_id = c("g3", "g1", "g2"),
        grna_target = c("Z", "A", "A"),
        vector_id = c("vZ", "vA", "vA"),
        spacer = c("a", "b", "c"),
        chr = "chr1", start = c(90, 50, 10), end = c(110, 70, 30)
    )
    object <- import_data(response, guides, targets, moi = "high")
    vectors <- object@grna_target_data_frame
    expect_identical(vectors$grna_id, c("vZ", "vA"))
    expect_identical(vectors$start, c(90, 10))
    expect_identical(vectors$end, c(110, 70))
    raw <- SingleCellExperiment::altExp(object@data, "grna")
    expect_equal(as.matrix(SummarizedExperiment::assay(raw, "counts")), as.matrix(guides))
    annotation <- SummarizedExperiment::rowData(raw)
    expect_identical(annotation$spacer, c("b", "c", "a"))
    expect_identical(annotation$vector_id, c("vA", "vA", "vZ"))
    expect_equal(
        as.matrix(get_grna_matrix(object)),
        rbind(vZ = c(c1 = 0, c2 = 5), vA = c(c1 = 7, c2 = 0))
    )

    # The midpoint of vA is 40, even before setting analysis parameters.
    cis <- construct_cis_pairs(
        object, distance_threshold = 0L,
        response_position_data_frame = data.frame(
            response_id = c("r1", "r2"), chr = "chr1", position = c(40L, 60L)
        )
    )
    expect_identical(cis$response_id, "r1")

    # The two guides have different spacers but define a single test.
    fit <- set_analysis_parameters(
        object, discovery_pairs = cis, grna_integration_strategy = "singleton",
        resampling_mechanism = "permutations", formula_object = ~1
    )
    expect_identical(nrow(fit@discovery_pairs), 1L)
})

test_that("dense and sparse logical guides give the same vector counts", {
    # The repeated TRUE for g1 represents one detection. The stored FALSE
    # for g2 must contribute zero.
    guides <- Matrix::sparseMatrix(
        i = c(1, 1, 2, 2), j = c(1, 1, 1, 2), x = c(TRUE, TRUE, FALSE, TRUE),
        dimnames = list(c("g1", "g2"), NULL), repr = "T"
    )
    targets <- data.frame(grna_id = c("g1", "g2"), grna_target = "A", vector_id = "v")
    for (input in list(guides, as.matrix(guides))) {
        object <- import_data(rbind(r1 = 1:2), input, targets, "low")
        expect_equal(as.numeric(get_grna_matrix(object)["v", ]), c(1, 1))
    }
})

test_that("import rejects ambiguous mappings before writing files", {
    guides <- rbind(g1 = 1:2, g2 = 2:1)
    response <- rbind(r1 = 1:2, r2 = 2:1)
    targets <- data.frame(grna_id = c("g1", "g2"), grna_target = "A")
    directory <- withr::local_tempdir()
    import <- function(mapping) {
        import_data(response, guides, mapping, "high",
            use_ondisc = TRUE, directory_to_write = directory
        )
    }

    # Repeated guide IDs are invalid even without a vector column.
    expect_error(import(rbind(targets, targets)), "Repeated IDs: g1, g2")
    targets$vector_id <- "v"
    expect_error(import(rbind(targets, targets[1, ])), "Repeated IDs: g1")
    expect_error(import(transform(targets, vector_id = NA_character_)), "vector_id")
    expect_error(import(transform(targets, grna_target = c("A", "B"))), "nested")
    expect_error(import(transform(targets, chr = c("chr1", "chr2"))), "same chromosome")
    expect_length(list.files(directory), 0L)
})

test_that("unmapped counts stay on the screen and out of vector analysis", {
    # In cell 1 the largest individual count is unmapped. In cell 2 the
    # two guides together outrank the non-targeting vector. Cell 4 has
    # only unmapped counts and should fail cellwise QC.
    guides <- rbind(
        g1 = c(3, 3, 0, 0, 1, 0),
        g2 = c(2, 2, 0, 0, 1, 0),
        nt = c(0, 4, 6, 0, 0, 7),
        other = c(20, 0, 1, 9, 8, 0)
    )
    response <- rbind(r1 = 1:6, r2 = 6:1)
    targets <- data.frame(
        grna_id = c("nt", "g2", "g1"),
        grna_target = c("non-targeting", "A", "A"),
        vector_id = c("control", "vA", "vA")
    )
    screen <- import_data(response, guides, targets, "low")
    counts <- get_grna_matrix(screen)
    expect_identical(rownames(counts), c("control", "vA"))
    expect_identical(colnames(counts), colnames(get_response_matrix(screen)))
    covariates <- get_cell_covariates(screen)
    expect_equal(covariates$grna_n_umis, c(5, 9, 6, 0, 2, 7))
    expect_equal(covariates$grna_n_nonzero, c(1, 2, 1, 0, 1, 1))

    # Count plots also accept vector IDs before analysis begins.
    plot <- plot_grna_count_distributions(
        screen, grnas_to_plot = "vA", return_indiv_plots = TRUE
    )[[1]]
    expect_equal(plot$data$bin_counts[plot$data$grna_expressions_bin == "5"], 2)

    fit <- set_analysis_parameters(
        screen, formula_object = ~ grna_n_umis + grna_n_nonzero,
        discovery_pairs = data.frame(grna_target = "A", response_id = "r1")
    )
    for (name in c("grna_n_umis", "grna_n_nonzero")) {
        expect_equal(unname(fit@covariate_matrix[, name]), covariates[[name]])
    }
    expect_output(show(fit), "targeting vectors")
    raw <- SingleCellExperiment::altExp(fit@data, "grna")
    expect_equal(unname(as.matrix(SummarizedExperiment::assay(raw, "counts"))), unname(guides))

    assigned <- assign_grnas(fit, method = "maximum", umi_fraction_threshold = 0.5)
    expect_identical(rownames(get_grna_assignments(assigned)), c("control", "vA"))
    expect_setequal(assigned@cells_w_zero_or_twoplus_grnas, c(4L, 5L))
    expect_equal(assigned@import_grna_assignment_info$max_grna_frac_umis[2], 5 / 9)

    qc <- suppressMessages(run_qc(
        assigned, n_nonzero_trt_thresh = 1L, n_nonzero_cntrl_thresh = 1L
    ))
    expect_identical(qc@cells_in_use, c(1L, 2L, 3L, 6L))

    # A second analysis must start from the same guides, with one row per
    # vector in the assignment matrix even when both guides have counts.
    reset <- set_analysis_parameters(assigned, formula_object = ~1)
    fit <- assign_grnas(reset, method = "thresholding", threshold = 5)
    expect_equal(which(as.matrix(get_grna_assignments(fit))["vA", ]), 1:2)
    expect_equal(get_grna_matrix(fit), counts)
    expect_equal(get_cell_covariates(fit), covariates)
    panels <- plot_assign_grnas(fit, grnas_to_plot = "vA", return_indiv_plots = TRUE)
    expect_identical(panels[[1]]$labels$y, "vector count")
    expect_equal(sort(panels[[1]]$data$g), sort(guides["g1", ] + guides["g2", ]))
})

test_that("matrix imports use the same vectors in memory and on disk", {
    skip_if_not_installed("ondisc")
    # Both matrices must have more than one ondisc chunk of entries.
    guides <- rbind(g1 = 3, g2 = 2, nt = 6, other = 11)[, rep(1, 600)]
    guides["nt", 1:300] <- 0
    response <- rbind(r1 = 1:600, r2 = 600:1)
    targets <- data.frame(
        grna_id = c("nt", "g1", "g2"),
        grna_target = c("non-targeting", "A", "A"),
        vector_id = c("vNT", "vA", "vA")
    )
    analyze <- function(backed) {
        screen <- import_data(
            response, guides, targets, "high", use_ondisc = backed,
            directory_to_write = withr::local_tempdir()
        )
        raw <- SingleCellExperiment::altExp(screen@data, "grna")
        individual <- SummarizedExperiment::assay(raw, "counts", withDimnames = FALSE)
        expect_identical(rownames(individual), rownames(guides))
        expect_equal(as.numeric(individual[4L, ]), guides["other", ])
        counts <- get_grna_matrix(screen)
        expect_identical(rownames(counts), c("vNT", "vA"))
        expect_equal(as.numeric(counts["vA", ]), rep(5, 600))
        fit <- set_analysis_parameters(
            screen, resampling_mechanism = "permutations",
            formula_object = ~ grna_n_umis
        )
        fit <- assign_grnas(fit, method = "thresholding", threshold = 5)
        list(
            counts = counts, covariates = get_cell_covariates(screen),
            design = fit@covariate_matrix, assignments = get_grna_assignments(fit)
        )
    }
    memory <- analyze(FALSE)
    expect_identical(rownames(memory$assignments), c("vNT", "vA"))
    expect_equal(Matrix::rowSums(memory$assignments), c(vNT = 300, vA = 600))
    expect_equal(analyze(TRUE), memory)

    # ondisc would truncate these two counts and turn 5 into 4.
    guides[1:2, 1] <- c(3.5, 1.5)
    directory <- withr::local_tempdir()
    expect_error(
        import_data(response, guides, targets, "high", use_ondisc = TRUE,
            directory_to_write = directory),
        "use_ondisc = FALSE"
    )
    expect_length(list.files(directory), 0L)
})

test_that("two guides per vector reproduce a pre-summed Bonferroni analysis", {
    # Split every count in the reference input between two distinct guides.
    # Neither guide alone reaches the assignment threshold of 40.
    inputs <- refactor_make_inputs()
    split <- inputs
    totals <- inputs$low_grna_matrix
    first <- floor(totals / 2)
    split$low_grna_matrix <- rbind(first, totals - first)
    mapping <- inputs$grna_target_data_frame
    mapping$vector_id <- mapping$grna_id
    mapping <- rbind(mapping, mapping)
    mapping$grna_id <- paste0("guide", seq_len(nrow(mapping)))
    mapping$spacer <- paste0("spacer", seq_len(nrow(mapping)))
    rownames(split$low_grna_matrix) <- mapping$grna_id
    split$grna_target_data_frame <- mapping

    analyze <- function(data) {
        fit <- refactor_prepare(data, refactor_case_definitions()$low_bonferroni)
        fit <- run_discovery_analysis(fit, print_progress = FALSE)
        list(
            assignments = get_grna_assignments(fit),
            retained = fit@cells_in_use,
            pairs = fit@discovery_pairs,
            results = get_result(fit, analysis = "run_discovery_analysis")
        )
    }
    reference <- analyze(inputs)
    expect_gt(nrow(reference$results), 0L)
    expect_equal(analyze(split), reference)
})
