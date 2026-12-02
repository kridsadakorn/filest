# FILEST 1.2.6

* ISSUE-009: The copyright holder in `LICENSE` is Kridsadakorn Chaichoompu
  again, as in FILEST 1.1.2.

# FILEST 1.2.5

* ISSUE-017: Reworded the package description to remove a word that CRAN's
  spell check flags ("polymorphism").

# FILEST 1.2.4

* ISSUE-012: `filest()` no longer fails when a setting has cases and
  `--pc=TRUE`. The arguments to `KRIS::cal.pc.projection()` were passed in the
  wrong order.
* ISSUE-013: `--riskratio`, `--no.case.snp`, `--missing`, `--pc` and
  `--fulloutput` are now optional, with defaults 1, 0, 0, `FALSE` and `FALSE`.
  A missing required parameter now gives a clear error.
* ISSUE-014: `TRUE` and `FALSE` in the setting file are no longer
  case-sensitive. Before, `--pc=true` was silently ignored.
* ISSUE-015: `filest()` now creates nested output directories and no longer
  warns when the output folder already exists.
* ISSUE-016: CI now also runs on `release-*` branches and uses
  `actions/checkout@v5`. Cleaned up `.Rbuildignore`.

# FILEST 1.2.3

* ISSUE-011: Rewrote the README and help pages to be easier to read. They now
  include a quick start, a table of setting-file parameters and a list of
  output files. The `filest()` example no longer runs the demo twice.

# FILEST 1.2.2

* ISSUE-010: Fixed spelling and grammar in the help pages, README, DESCRIPTION,
  NEWS and console messages, and replaced the dead Zenodo DOI badge.
  Documented the `--missing` setting and corrected the description of
  `--riskratio`.

# FILEST 1.2.1

* ISSUE-001: Rewrote `inst/CITATION` with `bibentry()`.
* ISSUE-002: Added `tests/testthat.R` so that `R CMD check` runs the tests.
* ISSUE-003: Updated the GitHub Actions workflow.
* ISSUE-004: `filest()` now restores `options()` and no longer calls
  `set.seed()`, so a seed set by the user is respected. Invalid settings raise
  an error instead of quitting R.
* ISSUE-005: Removed the unused dependency 'rARPACK', declared 'tools', and
  removed `LazyData`.
* ISSUE-006: `URL` and `BugReports` now point to GitHub.
* ISSUE-007: Removed dead links and badges from the README.


# FILEST 1.2.0

* Changed how random values are drawn for outliers. Outlier values now differ
  from those produced by earlier versions.

# FILEST 1.1.3

* Updated the GitLab URL in DESCRIPTION.

# FILEST 1.1.2

* Updated the package for R 4.0.

# FILEST 1.1.1

* Declared all imported packages in `FILEST_package.R`.

# FILEST 1.1.0

* Added the function `create.setting.file()`.


# FILEST 1.0.3

## Updates

* Removed the Rd files for internal functions.


# FILEST 1.0.2

## Updates

* Added references to the DESCRIPTION file.
* Added single quotes around software names in the DESCRIPTION file.
* Added checks for the output directory and the input file.


# FILEST 1.0.1

## Updates

* FILEST 1.0.1 is released under GPL-2 | GPL-3.

# FILEST 1.0.0

## NOTES

* Moved from version 0.3.7 to 1.0.0 for the first release.

## Updates

* Removed all code related to doMC and doParallel because it caused problems
  on Windows.

# FILEST 0.3.7

## Updates

* Added help pages for all functions.
* Added unit tests.

## Changes

* Removed `save.PC.plot()` and replaced it with `KRIS::plot3views()`.

# FILEST 0.3.6

## Initial project in GitLab

* Uploaded and synchronized all files.
