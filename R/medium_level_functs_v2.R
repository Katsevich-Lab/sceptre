# Report progress to the console or the batch log and return the current ID.
get_id_from_idx <- function(
    response_idx,
    print_progress,
    response_ids,
    print_multiple = 5L,
    gc_multiple = 200L,
    feature = "response",
    str = "Analyzing pairs containing ",
    f_name = NULL
) {
    if (
        (response_idx == 1 || response_idx %% print_multiple == 0) &&
            print_progress
    ) {
        msg <- paste0(
            str,
            feature,
            " ",
            as.character(response_ids[response_idx]),
            " (",
            response_idx,
            " of ",
            length(response_ids),
            ")\n"
        )
        if (!is.null(f_name)) {
            write(x = msg, file = f_name, append = TRUE)
        } else {
            message(msg, appendLF = FALSE)
        }
    }
    if (response_idx %% gc_multiple == 0) {
        gc() |> invisible()
    }
    response_id <- as.character(response_ids[response_idx])
    return(response_id)
}


# Return pairwise results and newly fitted response models for one batch.
test_permutation_batch <- function(
    batch,
    print_progress,
    response_matrix,
    covariate_matrix,
    cells_in_use,
    subset_to_nt_cells,
    response_precomputations,
    response_grna_group_pairs,
    grna_assignments,
    calibration_check,
    low_moi,
    run_outer_regression,
    B1,
    B2,
    B3,
    fit_parametric_curve,
    output_amount,
    side_code,
    control_group_complement,
    calibration_group_size,
    seed
) {
    response_matrix <- open_worker_counts(response_matrix)
    curr_response_ids <- batch$ids
    all_nt_idxs <- grna_assignments$all_nt_idxs

    # A C++ pointer cannot travel to another R process. Recreate the same
    # draws once per batch using the assignments already needed for testing.
    synthetic_idxs <- get_synthetic_permutation_idxs(
        grna_assignments = grna_assignments,
        B = B1 + B2 + B3,
        calibration_check = calibration_check,
        control_group_complement = control_group_complement,
        calibration_group_size = calibration_group_size,
        n_cells = length(cells_in_use),
        seed = seed
    )
    get_idx_f <- get_idx_vector_factory(
        calibration_check,
        grna_assignments$indiv_nt_grna_idxs,
        grna_assignments$grna_group_idxs,
        low_moi
    )
    precomp_out_list <- list()
    result_out_list <- vector(
        mode = "list",
        length = length(curr_response_ids)
    )

    for (response_idx in seq_along(curr_response_ids)) {
        response_id <- get_id_from_idx(
            response_idx,
            print_progress,
            curr_response_ids,
            f_name = batch$path
        )

        # load the expressions of the current response
        expression_vector <- load_row(
            mat = response_matrix,
            id = response_id
        )[cells_in_use]
        if (subset_to_nt_cells) {
            expression_vector <- expression_vector[all_nt_idxs]
        }

        # Test all the guide groups paired with this response.
        paired <- response_grna_group_pairs$response_id == response_id
        curr_df <- response_grna_group_pairs[paired, ]
        grna_groups <- as.character(curr_df$grna_group)

        if (run_outer_regression) {
            # Save a new fit only when there is no cached fit for this response.
            response_precomp <- response_precomputations[[response_id]]
            if (is.null(response_precomp)) {
                response_precomp <- perform_response_precomputation(
                    expressions = expression_vector,
                    covariate_matrix = covariate_matrix
                )
                precomp_out_list[[response_id]] <- response_precomp
            }
            pieces_precomp <- compute_precomputation_pieces(
                expression_vector,
                covariate_matrix,
                response_precomp$fitted_coefs,
                response_precomp$theta,
                full_test_stat = TRUE
            )
            curr_response_result <- perm_test_glm_factored_out(
                synthetic_idxs,
                B1,
                B2,
                B3,
                fit_parametric_curve,
                output_amount,
                grna_groups,
                expression_vector,
                pieces_precomp,
                get_idx_f,
                side_code
            )
        } else {
            curr_response_result <- discovery_ntcells_perm_test(
                synthetic_idxs,
                B1,
                B2,
                B3,
                fit_parametric_curve,
                output_amount,
                covariate_matrix,
                all_nt_idxs,
                grna_assignments$grna_group_idxs,
                grna_groups,
                expression_vector,
                side_code
            )
        }

        result_out_list[[response_idx]] <- construct_data_frame_v2(
            curr_df,
            curr_response_result,
            output_amount
        )
    }

    # prepare output
    ret_pass_qc <- data.table::rbindlist(result_out_list, fill = TRUE)
    return(list(
        ret_pass_qc = ret_pass_qc,
        precomp_out_list = precomp_out_list
    ))
}


# Return only the response fits that were not already cached.
fit_response_batch <- function(
    batch,
    print_progress,
    response_matrix,
    covariate_matrix,
    cells_in_use,
    subset_to_nt_cells,
    all_nt_idxs,
    response_precomputations
) {
    response_matrix <- open_worker_counts(response_matrix)
    curr_response_ids <- batch$ids
    precomp_out_list <- list()
    for (response_idx in seq_along(curr_response_ids)) {
        response_id <- get_id_from_idx(
            response_idx,
            print_progress,
            curr_response_ids,
            str = "Running precomputation on ",
            f_name = batch$path
        )

        if (!is.null(response_precomputations[[response_id]])) {
            next
        }
        expression_vector <- load_row(response_matrix, response_id)[
            cells_in_use
        ]
        if (subset_to_nt_cells) {
            expression_vector <- expression_vector[all_nt_idxs]
        }
        precomp_out_list[[response_id]] <- perform_response_precomputation(
            expressions = expression_vector,
            covariate_matrix = covariate_matrix
        )
    }
    precomp_out_list
}


# Return pairwise results for one batch of guide groups.
test_crt_batch <- function(
    batch,
    print_progress,
    response_matrix,
    covariate_matrix,
    cells_in_use,
    subset_to_nt_cells,
    response_precomputations,
    response_grna_group_pairs,
    grna_assignments,
    calibration_check,
    low_moi,
    run_outer_regression,
    B1,
    B2,
    B3,
    fit_parametric_curve,
    output_amount,
    side_code,
    seed
) {
    curr_grna_groups <- batch$ids
    all_nt_idxs <- grna_assignments$all_nt_idxs
    get_idx_f <- get_idx_vector_factory(
        calibration_check,
        grna_assignments$indiv_nt_grna_idxs,
        grna_assignments$grna_group_idxs,
        low_moi
    )
    result_out_list <- vector("list", length(curr_grna_groups))
    for (grna_group_idx in seq_along(curr_grna_groups)) {
        curr_grna_group <- get_id_from_idx(
            grna_group_idx,
            print_progress,
            curr_grna_groups,
            feature = "gRNA group",
            f_name = batch$path
        )

        # Reuse the same CRT draws for every response in this group.
        paired <- response_grna_group_pairs$grna_group == curr_grna_group
        curr_df <- response_grna_group_pairs[paired, ]
        response_ids <- as.character(curr_df$response_id)

        if (run_outer_regression) {
            curr_response_result <- crt_glm_factored_out(
                B1,
                B2,
                B3,
                fit_parametric_curve,
                output_amount,
                response_ids,
                response_precomputations,
                covariate_matrix,
                get_idx_f,
                curr_grna_group,
                subset_to_nt_cells,
                all_nt_idxs,
                response_matrix,
                side_code,
                cells_in_use,
                seed
            )
        } else {
            curr_response_result <- discovery_ntcells_crt(
                B1,
                B2,
                B3,
                fit_parametric_curve,
                output_amount,
                get_idx_f,
                response_ids,
                covariate_matrix,
                curr_grna_group,
                all_nt_idxs,
                response_matrix,
                side_code,
                cells_in_use,
                seed
            )
        }
        result_out_list[[grna_group_idx]] <- construct_data_frame_v2(
            curr_df,
            curr_response_result,
            output_amount
        )
    }
    data.table::rbindlist(result_out_list, fill = TRUE)
}
