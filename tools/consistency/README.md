# Frozen behavior suite

These tests run sceptre on small inputs and check that it reproduces the
reference results: what sceptre 0.99.1 outputs, recorded as JSON in the
[`reference-results/`](https://github.com/Katsevich-Lab/sceptre-hub/tree/main/reference-results) folder of sceptre-hub. That folder is the one copy
of the results, and its [`record/`](https://github.com/Katsevich-Lab/sceptre-hub/tree/main/reference-results/record)
folder holds the code that defines the cases, records them and compares a
fresh recording with them; pysceptre is checked against the same files. The
tests are meant for changes that should not alter results, such as the
restructuring of the R internals and the move to `SingleCellExperiment`.

This checkout reproduces the sceptre-hub commit named in `sceptre-hub-commit`,
and the tests source the recording code from that commit.

This is a developer lane. It is not run by `R CMD check`, and `tools/` is
excluded from the built package (`.Rbuildignore`), so it neither counts toward
the package size nor breaks the Bioconductor build with a platform's
last-digit differences. It runs in CI on pull requests
([`frozen-behavior.yaml`](../../.github/workflows/frozen-behavior.yaml)).

## Running

Install the version to check and check out sceptre-hub beside this repository
(or name its `reference-results/` folder in `SCEPTRE_REFERENCE_DIR`), at the
commit in `sceptre-hub-commit`. Then run the tests with the settings CI uses:

```sh
R CMD INSTALL .
export NOT_CRAN=true TESTTHAT_MAX_FAILS=Inf LANGUAGE=en \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 R_DATATABLE_NUM_THREADS=1
Rscript -e 'testthat::test_dir("tools/consistency/tests", package = "sceptre", load_package = "installed")'
```

The tests use whichever sceptre is installed first on the library path, so
install the version you mean to check. They say so when the sceptre-hub
checkout is not at the pinned commit. `LANGUAGE=en` matters because errors and
warnings are recorded as text, and single threads keep results reproducible.

## Layout

- `tests/helper-frozen.R`: finds the reference folder, sources its recording
  code, and records each case of a group afresh and compares it with its
  reference file.
- `tests/test-<group>.R`: one file per group of cases.
- `tests/test-inputs.R`: the inputs, the list of cases and their test files,
  and serial against parallel.
- `sceptre-hub-commit`: the sceptre-hub commit whose reference files this
  checkout reproduces.

The cases, what each check covers and the comparison rule are described in
[`record/README.md`](https://github.com/Katsevich-Lab/sceptre-hub/tree/main/reference-results/record/README.md).

## Public outputs and internal state

Each case has two checks: its public outputs, which a change that should keep
results must pass, and the internal state of the `sceptre_object`. A
restructuring that moves or redefines slots may set
`SCEPTRE_FROZEN_WAIVE_INTERNAL=true`; the internal checks are then skipped,
and the pull request must say so.

The matrix, Cell Ranger and Parse importers add a final `metadata = list()`
argument to their released signatures. The comparison adds `metadata` to
the expected list of defaults used by each recorded import. It still checks
the original arguments and outputs. The R API test also checks the new class layout and
both new exports, `updateObject()` and `import_data_from_sce()`.
The saved-object case opens its original RDS and
calls `updateObject()` before checking the original results.

The Parse fixture has no barcodes. For the public `import_parse` comparison
only, `expected_parse_import()` prefixes the recorded covariate row numbers
with `cell_` to get the expected IDs for both matrices and the covariates. It adjusts
only those labels in the expected post-import state and final observation.
The comparator still checks the counts and internal state. The helper leaves
the actual output and pinned 0.99.1 files untouched.

The `import_matrix_vector` input lists guide `g1` twice in the target table.
The test checks that import rejects this mapping and identifies `g1`.
The package tests use a valid mapping to check vector counts, including
repeated entries at the same matrix coordinate.

## H5MU fixtures

The same Hub checkout supplies the Perturb-seq format fixtures under
`perturb-seq-data-format/conformance`. The H5MU tests read a Python screen
with three modalities, copy it and reopen it with a different main
experiment. They also check that the reader rejects incompatible files.
These tests are separate from the 0.99.1 comparisons.

## Platforms

The tolerance is `SCEPTRE_FROZEN_TOLERANCE`, 1e-8 by default. CI runs macOS
with R 4.6.0, the recording platform, at 1e-8, and it must pass. Ubuntu runs
at 1e-6 as an informational job (`continue-on-error`) until it has passed in
CI. On Linux, the public check of `edge_intercept_only_nt` is skipped, because
its permutation p-values depend on ties (`platform_differences` in
`tests/helper-frozen.R`).

The separate `edge_two_sided_empirical_ties` case compares all public results
on both platforms. Its internal intercept is theoretically zero, and the
pinned Hub comparator accepts roundoff within machine epsilon for that
coefficient when running with a nonzero tolerance.

CI installs `R.utils`, which `data.table::fread()` needs to read the gzipped
Cell Ranger example files.

For the disk-backed workflow use
[ondisc 1.3.5 with the upstream pairwise QC fix](https://github.com/timothy-barry/ondisc/commit/589803edea2a66ad15e7f07186bee16c7739ab8c),
which the frozen-behavior CI job installs. Local runs can install that
revision with `pak::pkg_install("timothy-barry/ondisc@589803edea2a66ad15e7f07186bee16c7739ab8c")`.

## Accepting a change of results

When a change is meant to alter results, record the cases again as
[`record/README.md`](https://github.com/Katsevich-Lab/sceptre-hub/tree/main/reference-results/record/README.md) describes, commit the changed files to sceptre-hub
with the reason, then put that commit in `sceptre-hub-commit` in the pull
request that makes the change. A change to sceptre's internals that the
recording code reads is matched in sceptre-hub the same way. When a case
differs in CI, the run uploads every case as it recorded it, in the
reference files' layout.

Accept a change in these situations only, and explain each one in the pull
request:

- **A change is meant to alter results**, such as a bug fix.
- **The harness changed**, for example a new case or a new observed output.
- **The reference moves on**, for example to a new release.

Never accept one to make an unexplained difference go away.
