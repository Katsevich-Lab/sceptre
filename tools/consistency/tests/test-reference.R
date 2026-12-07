# The JSON reference files (written by ../export.R into sceptre-hub's
# reference-results folder) must agree with the snapshots, so that updated
# snapshots without a new export fail here. Nothing is run. CI fetches
# sceptre-hub and sets SCEPTRE_REFERENCE_DIR; locally, without it and without a
# sceptre-hub checkout beside this repository, the check is skipped.
source(test_path("..", "export.R"), local = TRUE)
reference_dir <- reference_dir(test_path(".."))
if (!nzchar(Sys.getenv("SCEPTRE_REFERENCE_DIR")) && !dir.exists(reference_dir)) {
    skip("no sceptre-hub reference-results folder; set SCEPTRE_REFERENCE_DIR")
}
manifest <- reference_read_json(file.path(reference_dir, "manifest.json"))

test_that("every case but api has a reference file", {
    expect_setequal(
        vapply(manifest$cases, function(entry) entry$case, ""),
        setdiff(names(consistency_cases()), "api")
    )
})

for (entry in manifest$cases) {
    local({
        file <- entry$file
        test_that(paste("reference file agrees with the snapshots:", entry$case), {
            case <- reference_read_json(file.path(reference_dir, file))
            expect_equal(
                reference_check_against_snapshots(
                    case,
                    test_path("_snaps"),
                    tolerance
                ),
                character()
            )
        })
    })
}
