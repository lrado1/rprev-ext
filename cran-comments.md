## Update

This is a patch release following rprev 1.1.0, which was published on CRAN on
2026-12-07. It is submitted shortly after that release because it fixes a bug
that silently produced incorrect results: `survfit()` for `prevalence` objects
matched categorical `newdata` values to the original factor levels by position,
so survival curves could be computed for the wrong group (for example, for
males when females were requested).

The release also removes deprecated `ggplot2` usage from the plot method for
`test_homogeneity()` results and from the diagnostics vignette. All examples now
run during `R CMD check` and are no longer wrapped in `\dontrun{}`; examples
that used outdated arguments, including the pre-1.0 `prevalence()` interface,
were updated.

## Test environments

* local Windows 11 x86_64 (build 26300), R 4.6.2 (2026-10-29 ucrt),
  `R CMD check --as-cran --no-manual`

## R CMD check results

* local Windows: 0 errors | 0 warnings | 0 notes

The local check used `--no-manual` because the available TinyTeX 2022
installation does not contain `makeindex` and cannot install 2026 TeX Live
components across releases.

The complete `testthat` suite passes with 236 tests and no failures, warnings,
or skips on local Windows.

## Downstream dependencies

The current CRAN package index lists no reverse dependencies for rprev.
