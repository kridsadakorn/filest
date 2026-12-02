## Update

This is an update of FILEST from version 1.1.2 (current CRAN) to 1.2.4.

* Fixes the CRAN check NOTE about old-style `citEntry()`/`personList()` in CITATION.
* URL and BugReports moved from GitLab to GitHub.
* Several bug fixes in `filest()` (see NEWS.md).

## Test environments

* local macOS (Darwin 24.2.0), R release
* GitHub Actions (R-CMD-check): macOS release; Windows release and devel;
  Ubuntu devel, release and oldrel-1. All passed.
* win-builder: R 4.6.2 (release) and R-devel (2026-11-17 r90926):
  0 errors | 0 warnings | 1 note each (see below)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Possibly misspelled words in DESCRIPTION: polymorphism

  "polymorphism" is correctly spelled. It is part of the standard term
  "single-nucleotide polymorphism (SNP)".

(Local run with `--as-cran --no-manual` showed only two NOTEs caused by the
local machine: no `pandoc` installed and the clock could not be verified.)

## Reverse dependencies

There are no reverse dependencies.
