construct_data_frame_v2 <- function(
    curr_df,
    curr_response_result,
    output_amount
) {
    curr_df$p_value <- vapply(
        X = curr_response_result,
        FUN = function(l) l$p,
        FUN.VALUE = numeric(1)
    )
    fold_change <- vapply(
        curr_response_result,
        FUN = function(l) l$fc,
        FUN.VALUE = numeric(1)
    )
    curr_df$fold_change <- fold_change
    curr_df$se_fold_change <- vapply(
        curr_response_result,
        FUN = function(l) l$se,
        FUN.VALUE = numeric(1)
    )
    curr_df$log_2_fold_change <- log(fold_change) / log(2)
    if (output_amount >= 2L) {
        curr_df$stage <- vapply(
            curr_response_result,
            FUN = function(l) l$stage,
            FUN.VALUE = integer(1)
        )
        curr_df$z_orig <- vapply(
            curr_response_result,
            FUN = function(l) l$z_orig,
            FUN.VALUE = numeric(1)
        )
        curr_df$xi <- vapply(
            curr_response_result,
            FUN = function(l) l$sn_params[1L],
            FUN.VALUE = numeric(1)
        )
        curr_df$omega <- vapply(
            curr_response_result,
            FUN = function(l) l$sn_params[2L],
            FUN.VALUE = numeric(1)
        )
        curr_df$alpha <- vapply(
            curr_response_result,
            FUN = function(l) l$sn_params[3L],
            FUN.VALUE = numeric(1)
        )
    }
    if (output_amount >= 3L) {
        to_append <- lapply(curr_response_result, FUN = function(l) {
            m <- data.table::as.data.table(matrix(l$resampling_dist, nrow = 1))
            colnames(m) <- paste0("z_null_", seq(1L, ncol(m)))
            m
        }) |>
            data.table::rbindlist(fill = TRUE)
        curr_df <- cbind(curr_df, to_append)
    }
    return(curr_df)
}


auto_construct_formula_object <- function(
    cell_covariates,
    include_grna_covariates
) {
    MAX_N_LEVELS_ALLOWED <- 15L
    cell_covariate_names <- colnames(cell_covariates)
    cell_covariate_names <- cell_covariate_names[
        cell_covariate_names != "response_p_mito"
    ]
    if (!include_grna_covariates) {
        # by default, do not use grna count-based covariates in low moi
        cell_covariate_names <- cell_covariate_names[
            !(cell_covariate_names %in% c("grna_n_umis", "grna_n_nonzero"))
        ]
    }
    form_str <- vapply(
        cell_covariate_names,
        function(curr_name) {
            count_based_covariate <- grepl(
                pattern = "n_umis|n_nonzero",
                x = curr_name
            )
            if (count_based_covariate) {
                if (any(cell_covariates[[curr_name]] == 0)) {
                    out <- paste0("log(", curr_name, "+1)")
                } else {
                    out <- paste0("log(", curr_name, ")")
                }
            } else {
                if (
                    length(unique(cell_covariates[[curr_name]])) >=
                        MAX_N_LEVELS_ALLOWED
                ) {
                    out <- NA_character_
                } else {
                    out <- curr_name
                }
            }
            return(out)
        },
        FUN.VALUE = character(1)
    ) |>
        stats::na.omit() |>
        paste0(collapse = " + ")
    form <- paste0("~ ", form_str) |> stats::as.formula()
    return(form)
}


auto_compute_cell_covariates <- function(
    response_matrix,
    grna_matrix,
    extra_covariates,
    response_names
) {
    # compute the response covariates
    covariate_df <- compute_cell_covariates(
        matrix_in = response_matrix,
        feature_names = response_names,
        compute_p_mito = TRUE,
        compute_max_feature = FALSE
    )
    colnames(covariate_df) <- paste0("response_", colnames(covariate_df))

    # compute the grna covariates
    grna_covariate_df <- compute_cell_covariates(
        matrix_in = grna_matrix,
        feature_names = character(0),
        compute_p_mito = TRUE,
        compute_max_feature = TRUE
    )
    colnames(grna_covariate_df) <- paste0("grna_", colnames(grna_covariate_df))
    covariate_df <- cbind(covariate_df, grna_covariate_df)

    # if extra covariates have been provided, add those as well
    if (nrow(extra_covariates) >= 1L) {
        covariate_df <- cbind(covariate_df, extra_covariates)
    }
    cell_ids <- colnames(response_matrix)
    if (!is.null(cell_ids)) {
        rownames(covariate_df) <- cell_ids
    }
    return(covariate_df)
}


# Return the supplied seed as an integer or draw one from R's RNG.
# Resolve it once when setting parameters so all stages reuse the same seed.
resolve_seed <- function(seed) {
    if (is.null(seed)) {
        return(sample.int(.Machine$integer.max, 1L))
    }
    if (
        !is.numeric(seed) ||
            length(seed) != 1L ||
            !is.finite(seed) ||
            seed != round(seed) ||
            seed < 0 ||
            seed > .Machine$integer.max
    ) {
        stop(
            "`seed` must be NULL or a single whole number between 0 and ",
            .Machine$integer.max,
            ".",
            call. = FALSE
        )
    }
    as.integer(seed)
}
