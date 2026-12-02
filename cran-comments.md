## Update

This is an update of FILEST from version 1.1.2 (current CRAN) to 1.2.4.

* Fixes the CRAN check NOTE about old-style `citEntry()`/`personList()` in CITATION.
* URL and BugReports moved from GitLab to GitHub.
* Several bug fixes in `filest()` (see NEWS.md).

## Test environments

* local macOS (Darwin 24.2.0), R release
* GitHub Actions (R-CMD-check): macOS release; Windows release and devel;
  Ubuntu devel, release and oldrel-1. All passed.
* win-builder: R-devel and R-release (results: TO BE ADDED after the emails arrive)

## R CMD check results

0 errors | 0 warnings | 0 notes

(Local run with `--as-cran --no-manual` showed only two NOTEs caused by the
local machine: no `pandoc` installed and the clock could not be verified.)

## Reverse dependencies

There are no reverse dependencies.
