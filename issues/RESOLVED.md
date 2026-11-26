# Resolved issues

Newest first.

---

### ISSUE-016: CI misses release branches; loose .Rbuildignore
- Reported: 2026-11-26
- Type: ci
- Planned bump: patch
- Status: resolved
- Description: The workflow only ran on pushes to main/master, so pushes to release-1.2.1 were never checked. actions/checkout@v4 runs on Node 20, which GitHub is retiring. .Rbuildignore had unanchored patterns (e.g. `packages_*` matched any path containing "packages").
- Resolved: 2026-11-26
- Version: 1.2.4
- Files: .github/workflows/R-CMD-check.yaml, .Rbuildignore, .gitignore
- Commit: ISSUE-012..016: Fix filest() bugs found by local testing, update CI (v1.2.4)
- Verification: local R CMD check --as-cran --no-manual (R 4.1.3): Status 1 NOTE (machine clock only); tests: FAIL 0, PASS 57. CI changes need a push to verify.

### ISSUE-015: filest() cannot create nested output directories
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: dir.create() was not recursive, so out = "a/b" failed with NA when "a" did not exist; reruns warned "already exists".
- Resolved: 2026-11-26
- Version: 1.2.4
- Files: R/filest.R, tests/testthat/test_issues.R
- Commit: ISSUE-012..016: Fix filest() bugs found by local testing, update CI (v1.2.4)
- Verification: regression test in tests/testthat/test_issues.R; local R CMD check --as-cran: 1 NOTE (clock), PASS 57

### ISSUE-014: TRUE/FALSE in the setting file are case-sensitive
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: `--pc=true` was silently treated as FALSE.
- Resolved: 2026-11-26
- Version: 1.2.4
- Files: R/filest.R, tests/testthat/test_issues.R
- Commit: ISSUE-012..016: Fix filest() bugs found by local testing, update CI (v1.2.4)
- Verification: regression test in tests/testthat/test_issues.R; local R CMD check --as-cran: 1 NOTE (clock), PASS 57

### ISSUE-013: Leaving out an optional parameter crashes filest()
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: Without a `--missing`, `--pc` or `--fulloutput` line, filest() stopped with "missing value where TRUE/FALSE needed". Missing required parameters gave the same cryptic error.
- Resolved: 2026-11-26
- Version: 1.2.4
- Files: R/filest.R, README.Rmd, README.md, man/filest.Rd, tests/testthat/test_issues.R
- Commit: ISSUE-012..016: Fix filest() bugs found by local testing, update CI (v1.2.4)
- Verification: regression test in tests/testthat/test_issues.R; local R CMD check --as-cran: 1 NOTE (clock), PASS 57

### ISSUE-012: filest() fails with cases and --pc=TRUE
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: Error "'x' must be an array of at least two dimensions". filest() called KRIS::cal.pc.projection(X, iid, status, ...) but the signature is (X, status, individual_id, labels), so the IDs were used as case/control status.
- Resolved: 2026-11-26
- Version: 1.2.4
- Files: R/filest.R, tests/testthat/test_issues.R
- Commit: ISSUE-012..016: Fix filest() bugs found by local testing, update CI (v1.2.4)
- Verification: regression test in tests/testthat/test_issues.R; local R CMD check --as-cran: 1 NOTE (clock), PASS 57

### ISSUE-011: README and help pages hard to read
- Reported: 2026-11-26
- Type: docs
- Planned bump: patch
- Status: resolved
- Description: The README and help pages listed parameters as long run-on items, did not describe the output files, and the demo output in the README was long console logging.
- Resolved: 2026-11-26
- Version: 1.2.3
- Files: README.Rmd, README.md (knitted), R/filest.R, R/FILEST_package.R, man/, NEWS.md
- Commit: ISSUE-011: Rewrite README and help pages for readability (v1.2.3)
- Verification: local R CMD check --as-cran --no-manual (R 4.1.3, with pandoc): Status 1 NOTE (machine clock only); tests: FAIL 0, PASS 42

### ISSUE-010: Spelling and grammar mistakes in the documentation
- Reported: 2026-11-26
- Type: docs
- Planned bump: patch
- Status: resolved
- Description: Typos ("Combind", "devided", "suggessfully", "maker", "DESCRRIPTION", "Romoved"), broken sentences in README, DESCRIPTION and NEWS, `--riskratio` described as "A number of replicates", `--missing` undocumented, wrong return value for create.template.setting(); the Zenodo DOI badge returned 404 (now points to the concept DOI 10.5281/zenodo.4499544).
- Resolved: 2026-11-26
- Version: 1.2.2
- Files: DESCRIPTION, NEWS.md, README.Rmd, README.md (knitted), R/FILEST_package.R, R/filest.R, man/
- Commit: ISSUE-010: Fix spelling and grammar in documentation (v1.2.2)
- Verification: local R CMD check --as-cran --no-manual (R 4.1.3): 0 errors, 0 warnings, NOTEs only for the machine clock and missing pandoc; tests: FAIL 0, PASS 42. The PDF manual was not built locally (LaTeX lacks inconsolata.sty).

### ISSUE-007: Dead links and badges in README
- Reported: 2026-11-26
- Type: docs
- Planned bump: patch
- Status: resolved
- Description: bio3 URL times out; Travis and codecov badges point to services this repo no longer uses.
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: README.Rmd, README.md (edited by hand, not knitted)
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: urlchecker::url_check() re-run after the edit

### ISSUE-006: URL and BugReports point to GitLab
- Reported: 2026-11-26
- Type: docs
- Planned bump: patch
- Status: resolved
- Description: GitHub is the source of truth; the GitLab project is marked archived.
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: DESCRIPTION
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: local R CMD check --as-cran (R 4.1.3): 0 errors, 0 warnings

### ISSUE-005: Unused and undeclared dependencies
- Reported: 2026-11-26
- Type: cran
- Planned bump: patch
- Status: resolved
- Description: rARPACK was imported but never called; tools:: was used but not declared; LazyData set without data/.
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: DESCRIPTION, NAMESPACE, R/, man/FILEST-package.Rd
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: local R CMD check --as-cran (R 4.1.3): 0 errors, 0 warnings

### ISSUE-004: filest() changes global state and can quit R
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: options() not restored, user's seed overridden by set.seed(), get.para() called quit().
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: R/filest.R, tests/testthat/test_issues.R
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: local R CMD check --as-cran (R 4.1.3): 0 errors, 0 warnings; regression tests passed

### ISSUE-003: GitHub Actions workflow is broken
- Reported: 2026-11-26
- Type: ci
- Planned bump: patch
- Status: resolved
- Description: Used ubuntu-16.04 and r-lib/actions@v1.
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: .github/workflows/R-CMD-check.yaml
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: NOT verified: needs a push

### ISSUE-002: Tests never run in R CMD check
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch
- Status: resolved
- Description: tests/testthat.R was missing.
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: tests/testthat.R
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: local R CMD check --as-cran (R 4.1.3): 0 errors, 0 warnings; tests: FAIL 0, PASS 42

### ISSUE-001: Old-style CITATION file
- Reported: 2026-11-26
- Type: cran
- Planned bump: patch
- Status: resolved
- Description: CRAN NOTE on r-devel Debian for 1.1.2: citEntry() and personList().
- Resolved: 2026-11-26
- Version: 1.2.1
- Files: inst/CITATION
- Commit: the commit titled "ISSUE-001..007 ... (v1.2.1)"
- Verification: local R CMD check --as-cran (R 4.1.3): 0 errors, 0 warnings; the NOTE is r-devel only, so CI or win-builder devel must confirm
