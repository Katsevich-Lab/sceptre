# Frozen behavior suite: each case is recorded afresh, as ../export.R records
# it, and compared with its reference file in sceptre-hub's reference-results
# folder, the one copy of the recorded results (see ../README.md). Each
# test-<group>.R file checks one group of cases.
source(test_path("..", "harness.R"), local = TRUE)
source(test_path("..", "export.R"), local = TRUE)
input_dir <- test_path("inputs")
waive_internal <- identical(Sys.getenv("SCEPTRE_FROZEN_WAIVE_INTERNAL"), "true")
tolerance <- as.numeric(Sys.getenv("SCEPTRE_FROZEN_TOLERANCE", "1e-8"))

# The reference files: SCEPTRE_REFERENCE_DIR (CI sets it to the pinned commit
# of sceptre-hub), or a sceptre-hub checkout beside this repository.
reference_folder <- reference_dir(test_path(".."))
if (!file.exists(file.path(reference_folder, "manifest.json"))) {
    stop(
        "No reference files at ", reference_folder, ": check out sceptre-hub ",
        "beside this repository or set SCEPTRE_REFERENCE_DIR.",
        call. = FALSE
    )
}
local({
    pinned <- reference_hub_commit(test_path(".."))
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
            entry <- Filter(function(e) identical(e$case, case_name), manifest$cases)
            fresh <- reference_write_case(
                reference_record_case(case_name, cases, input_dir, meta),
                fresh_folder
            )
            expected <- if (length(entry)) {
                reference_read_json(file.path(reference_folder, entry[[1L]]$file))
            }
            compare <- function(part) {
                if (is.null(expected)) {
                    return(paste0(case_name, ": no reference file"))
                }
                differences <- reference_compare_case(fresh, expected, tolerance, part)
                if (length(differences)) {
                    message(paste(utils::head(differences, 20L), collapse = "\n"))
                }
                differences
            }
            test_that(paste("public outputs:", case_name), {
                difference <- platform_differences[[case_name]]
                skip_if(
                    !is.null(difference) &&
                        tolower(Sys.info()[["sysname"]]) == difference[[1L]],
                    difference[[2L]]
                )
                expect_equal(compare("public"), character())
            })
            # A restructuring that moves slots may waive these checks, and must
            # then say so in its pull request.
            test_that(paste("internal state:", case_name), {
                skip_if(waive_internal, "internal state waived")
                expect_equal(compare("internal"), character())
            })
        })
    }
}
