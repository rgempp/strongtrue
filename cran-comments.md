## Release summary

This is the first submission of `strongtrue` (1.0.0).

## Test environments

* Local: Windows 11 x64, R 4.6.2 (`R CMD check --as-cran`).
* win-builder: R-devel (2026-12-17 r91109) and R-release (4.6.2).
* GitHub Actions: ubuntu-latest (R-devel, R-release, R-oldrel-1),
  windows-latest (R-release) and macos-latest (R-release).

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Notes for the CRAN team

* The `epqr` and `epqr_scale` datasets are aggregated score frequency
  distributions and conversion tables from the author's own published study
  (Gempp & Chesta, 2007); they contain no individual records.
* Examples that take more than a few seconds (`profile_k()`) are wrapped in
  `\donttest{}`.
