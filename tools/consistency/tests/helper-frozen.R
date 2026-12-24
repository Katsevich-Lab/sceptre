# Frozen behavior suite: each of sceptre's reference cases is recorded afresh
# with the installed sceptre and compared with its reference file. The cases,
# the code that records and compares them, and the reference files are in
# sceptre-hub's reference-results folder, at the commit pinned in
# ../sceptre-hub-commit (see ../README.md). Each test-<group>.R file checks one
# group of cases.

# The reference-results folder: SCEPTRE_REFERENCE_DIR (CI sets it to the pinned
# commit of sceptre-hub), or a sceptre-hub checkout beside this repository.
reference_folder <- Sys.getenv(
    "SCEPTRE_REFERENCE_DIR",
    test_path("..", "..", "..", "..", "sceptre-hub", "reference-results")
)
if (!file.exists(file.path(reference_folder, "manifest.json"))) {
    stop(
        "No reference files at ", reference_folder, ": check out sceptre-hub ",
        "beside this repository or set SCEPTRE_REFERENCE_DIR.",
        call. = FALSE
    )
}
record_dir <- file.path(reference_folder, "record")
source(file.path(record_dir, "harness.R"), local = TRUE)
source(file.path(record_dir, "export.R"), local = TRUE)
input_dir <- file.path(record_dir, "inputs")

# Only the saved-object workflow needs to upgrade its input. Tell the
# recorder which object came from the file so it can trace later calls.
read_saved_analysis <- function(path) {
    object <- sceptre::updateObject(base::readRDS(path))
    reference_recorder$saved_object <- object
    object
}
environment(consistency_case_saved_object_0_99_0) <- list2env(
    list(readRDS = read_saved_analysis),
    parent = environment(consistency_case_saved_object_0_99_0)
)

# Compare the on-disk input against its saved slots. slotNames() follows the
# current class definition, which has changed since the fixture was written.
reference_saved_object_slots <- function(path) {
    saved <- attributes(readRDS(path))
    lapply(saved[names(saved) != "class"], function(slot) {
        reference_encode(consistency_plain(slot))
    })
}

# Parse supplies no barcodes. Derive the expected text IDs from the
# frozen covariate row numbers, independently of the current import.
expected_parse_import <- function(expected) {
    imported <- expected$observation$value
    row_numbers <- reference_decode_vector(imported$tables$cell_covariates$row_names)
    labels <- list(type = "character", values = as.list(paste0("cell_", row_numbers)))

    # The recorder saves the screen both after the call and in the final
    # observation. Change only the cell labels in each expected copy.
    label_screen <- function(screen) {
        screen$tables$cell_covariates$row_names <- labels
        screen$response_matrix$dimnames[[2L]] <- labels
        screen$grna_matrix$dimnames[[2L]] <- labels
        screen
    }
    after <- expected$calls[[1L]]$state_after
    after$tables$cell_covariates$row_names <- labels
    after$import <- label_screen(after$import)
    expected$calls[[1L]]$state_after <- after
    expected$observation$value <- label_screen(imported)
    expected
}

# The recorder includes every argument left at its default. None of the
# frozen imports supplies the new metadata argument.
screen_importers <- c("import_data", "import_data_from_cellranger", "import_data_from_parse")
compare_frozen_case <- reference_compare_case
reference_compare_case <- function(actual, expected, tolerance, part) {
    if (identical(part, "public") && identical(expected$case, "import_parse")) {
        expected <- expected_parse_import(expected)
    }
    for (i in seq_along(expected$calls)) {
        call <- expected$calls[[i]]
        if (call[["function"]] %in% screen_importers) {
            expected$calls[[i]]$defaults_used <- c(call$defaults_used, list("metadata"))
        }
    }
    compare_frozen_case(actual, expected, tolerance, part)
}

local({
    pinned <- trimws(readLines(test_path("..", "sceptre-hub-commit"), n = 1L))
    checked_out <- reference_git("-C", reference_folder, "rev-parse", "HEAD")
    if (length(checked_out) && !identical(checked_out, pinned)) {
        message(
            "The sceptre-hub checkout is at ", substr(checked_out, 1, 9),
            "; this sceptre is pinned to ", substr(pinned, 1, 9),
            " (tools/consistency/sceptre-hub-commit)."
        )
    }
})
manifest <- reference_read_json(file.path(reference_folder, "manifest.json"))
waive_internal <- identical(Sys.getenv("SCEPTRE_FROZEN_WAIVE_INTERNAL"), "true")
tolerance <- as.numeric(Sys.getenv("SCEPTRE_FROZEN_TOLERANCE", "1e-8"))

# Where the fresh recordings are written: SCEPTRE_REFERENCE_OUT (CI uploads it
# when a case differs, ready to replace the reference files), or a temporary
# folder.
fresh_folder <- Sys.getenv("SCEPTRE_REFERENCE_OUT", tempfile("sceptre-reference-"))
meta <- list(sceptre_version = as.character(utils::packageVersion("sceptre")), sceptre_commit = "")

# Cases that differ by platform for a documented reason (../README.md,
# "Platforms"), skipped on that platform: case = c(os, reason).
platform_differences <- list(
    edge_intercept_only_nt = c(
        "linux",
        "permutation statistics tie the observed one; tie counts differ by platform"
    )
)

check_cases <- function(group) {
    cases <- consistency_cases()
    for (name in names(cases)[vapply(cases, `[[`, "", "group") == group]) {
        # The recorded mapping lists g1 twice. Import now stops before
        # producing the inflated counts saved in the 0.99.1 reference.
        if (name == "import_matrix_vector") {
            test_that("vector import rejects the repeated g1 mapping", {
                result <- consistency_case_import_matrix_vector()
                expect_match(result$error, "Repeated IDs: g1", fixed = TRUE)
                expect_null(result$value)
            })
            next
        }
        local({
            case_name <- name
            differences <- reference_check_case(
                case_name, reference_folder, manifest, input_dir, fresh_folder, meta, tolerance
            )
            report <- function(part) {
                if (length(differences[[part]])) {
                    message(paste(utils::head(differences[[part]], 20L), collapse = "\n"))
                }
                differences[[part]]
            }
            test_that(paste("public outputs:", case_name), {
                difference <- platform_differences[[case_name]]
                skip_if(
                    !is.null(difference) &&
                        tolower(Sys.info()[["sysname"]]) == difference[[1L]],
                    difference[[2L]]
                )
                expect_equal(report("public"), character())
            })
            # A restructuring that moves slots may waive these checks, and must
            # then say so in its pull request.
            test_that(paste("internal state:", case_name), {
                skip_if(waive_internal, "internal state waived")
                expect_equal(report("internal"), character())
            })
        })
    }
}
