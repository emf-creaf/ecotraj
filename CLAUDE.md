# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Overview

`ecotraj` is an R package (on CRAN) for Ecological Trajectory Analysis
(ETA): analysing temporal dynamics of ecological entities as
trajectories in a multivariate space defined only through a distance
matrix. It covers several frameworks: ETA (general metrics, comparison,
transformations), CETA (cyclical trajectories), EQA (ecological quality
vs. reference envelopes), RMA (relative movements), and 2TAT
(telemetry). Uses Rcpp for geometric primitives. Development happens on
the `devel` branch; `main` is the release branch (CI runs R-CMD-check on
push/PR to main).

## Commands

Run from the package root in R (or via `Rscript -e '...'`):

``` r

devtools::document()      # regenerate man/*.Rd and NAMESPACE from roxygen (never edit these by hand)
devtools::load_all()      # load package for interactive development (compiles src/)
devtools::test()          # run all testthat tests
testthat::test_file("tests/testthat/test_ETA.R")   # single test file (after load_all)
devtools::test(filter = "CETA")                     # tests matching a file name
devtools::check()         # full R CMD check
Rcpp::compileAttributes() # after changing // [[Rcpp::export]] in src/*.cpp (regenerates RcppExports.*)
devtools::build_readme()  # README.md is generated from README.Rmd — edit the .Rmd
pkgdown::build_site()     # website (config in _pkgdown.yml)
```

Datasets in `data/` are produced by `data-raw/generate_data.R` (via
[`usethis::use_data`](https://usethis.r-lib.org/reference/use_data.html)).
Vignettes are excluded from the package build (`.Rbuildignore`) and only
appear on the pkgdown site.

## Architecture

**Core data structure.** Almost every function takes an object of class
`trajectories` created by `defineTrajectories(d, sites, surveys, times)`
(`R/defineTrajectories.R`): a list with `d` (a `dist` object among all
ecological states) and `metadata` (data frame with `sites`, `surveys`,
`times`). All computations work from distances, not coordinates (except
`*2D()` helper variants and
[`trajectoryPlot()`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)
which take coordinates).

**Subclasses.** Three derived classes prepend to the class vector
(`c("<sub>", "trajectories", "list")`) and add an extra metadata column
used as the trajectory identifier instead of `sites`: - `cycles` →
`metadata$cycles` (from
[`extractCycles()`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md),
`R/trajectoryCyclical.R`) - `fd.trajectories` → `metadata$fdT` (from
[`extractFixedDateTrajectories()`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)) -
`sections` → `metadata$sections` (from
[`extractTrajectorySections()`](https://emf-creaf.github.io/ecotraj/reference/trajectorySections.md),
`R/trajectorySections.R`)

Generic functions (`trajectoryDistances`, `trajectoryConvergence`,
`segmentDistances`, `subsetTrajectories`, `dynamicVariation`,
`is.synchronous`, metrics, etc.) dispatch manually with an
`if(inherits(x, "fd.trajectories")) ... else if(inherits(x, "cycles")) ... else if(inherits(x, "sections"))`
block that swaps the grouping variable (and sometimes adjusts times,
e.g. cycles re-zero times for TSPD). When adding a new function or
subclass, follow this pattern and keep all such blocks consistent.
Cycles may contain duplicated “external” states at cycle boundaries (see
`metadata$internal`), which some functions handle specially.

**C++ layer.** `src/trajectories.cpp` holds the geometric primitives
(triangle inequality / metricity, projection of a point onto a segment,
angles between consecutive segments, point-to-segment distances,
segment-to-segment distances, cluster distances). They are exported with
dot-prefixed names (`.projectionC`, `.twoSegmentDistanceC`, …) and
called internally from R. The `add` argument used across many functions
controls adding a constant to force triangle inequality when needed.

**File organisation.** `R/trajectoryMetrics.R` (single-trajectory
metrics), `R/trajectoryComparison.R` (pairwise distances, convergence,
correspondence, shifts), `R/transformTrajectories.R` (smoothing,
centering, averaging, interpolation), `R/referenceEnvelopes.R` (EQA),
`R/trajectoryRMA.R` (relative movements), plotting in `*Plot*.R` files.
`R/documentation*.R` files only hold roxygen docs for datasets.
Package-level imports and `@useDynLib` live in `R/ecotraj-package.R`;
`R/trajectoryClustering.R` is largely commented out.

## Conventions

- Documentation is roxygen2 with markdown enabled; when adding/renaming
  exported functions, also update the function tables in `README.Rmd`
  and `_pkgdown.yml` reference index.
- Record user-visible changes in `NEWS.md`; bump `Version`/`Date` in
  `DESCRIPTION` on releases.
- Only `MASS` and `vegan` are hard imports; packages in `Suggests`
  (smacof, ggplot2, …) must not be required by package code paths.
