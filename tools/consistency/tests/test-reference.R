# The JSON reference files in ../reference (written by ../export.R) must agree
# with the snapshots, so that updated snapshots without a new export fail here.
# Both are committed files: nothing is run.
source(test_path("..", "export.R"), local = TRUE)
reference_dir <- test_path("..", "reference")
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
