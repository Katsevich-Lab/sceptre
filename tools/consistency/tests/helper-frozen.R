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
# Keep the fixture and its recorded outputs frozen. Open this old RDS the same
# way a user would, by upgrading it after base R deserializes it.
environment(consistency_case_saved_object_0_99_0) <- list2env(
    list(readRDS = function(path) {
        object <- sceptre::updateObject(base::readRDS(path))
        reference_recorder$saved_object <- object
        object
    }),
    parent = environment(consistency_case_saved_object_0_99_0)
)
source(file.path(record_dir, "export.R"), local = TRUE)

# Parse inputs lack barcodes. Expect the recorded positional identifiers as
# text on the covariates and as column names on both count matrices.
label_parse_screen <- function(screen, labels) {
    screen$tables$cell_covariates$row_names <- labels
    screen$response_matrix$dimnames[[2L]] <- labels
    screen$grna_matrix$dimnames[[2L]] <- labels
    screen
}

compare_frozen_case <- reference_compare_case
reference_compare_case <- function(actual, expected, tolerance, part) {
    if (identical(part, "public") && identical(expected$case, "import_parse")) {
        saved_import <- expected$observation$value
        cell_ids <- reference_decode_vector(saved_import$tables$cell_covariates$row_names)
        labels <- list(type = "character", values = as.list(as.character(cell_ids)))
        after <- expected$calls[[1L]]$state_after
        after$tables$cell_covariates$row_names <- labels
        after$import <- label_parse_screen(after$import, labels)
        expected$calls[[1L]]$state_after <- after
        expected$observation$value <- label_parse_screen(saved_import, labels)
    }
    compare_frozen_case(actual, expected, tolerance, part)
}

# Compare the on-disk input against its saved slots. slotNames() follows the
# current class definition, which has changed since the fixture was written.
reference_saved_object_slots <- function(path) {
    saved <- attributes(readRDS(path))
    lapply(saved[names(saved) != "class"], function(slot) {
        reference_encode(consistency_plain(slot))
    })
}
input_dir <- file.path(record_dir, "inputs")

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
