# Changelog

## ecotraj 1.3.0

- Functions trajectoryPlot() and trajectoryPCoA() can display labelled
  reference points (argument ‘reference’ in trajectoryPlot() and
  metadata column ‘reference’ in trajectoryPCoA()). Function
  defineTrajectories() gains argument ‘reference’ to add reference
  points to metadata (with missing sites, surveys and times).
- Function subsetTrajectories() drops reference points by default (new
  argument ‘drop_reference’). Trajectory analysis and transformation
  functions remove reference points from their input.
- New function trajectoryReferenceComparison() to calculate distances
  and fuzzy memberships (fuzzy C-means) of trajectory states to
  reference points. Reference points sharing the same label are
  interpreted as a group (envelope), and distances (and memberships) are
  calculated with respect to the group centroid.
- Functions extractCycles(), extractFixedDateTrajectories() and
  extractTrajectorySections() gain argument ‘drop_reference’ to keep
  reference points in their output (e.g. to be used in
  trajectoryReferenceComparison()).
- Functions cyclePCoA() and fixedDateTrajectoryPCoA() display reference
  points, if present in their input.
- In plotting functions, reference points sharing the same label
  (groups) are drawn with the same style and labelled once (at the group
  mean position). Arguments ‘ref.pch’, ‘ref.col’ and ‘ref.cex’ are
  recycled over groups or matched to group labels if named.
- Functions smoothTrajectories(), averageTrajectories() and
  interpolateTrajectories() gain argument ‘drop_reference’ to keep
  reference points in their output (reference points do not affect
  transformations).

## ecotraj 1.2.3

- New function trajectoryCorrelation() to perform a Mantel test between
  the state distances of two trajectory objects (uses vegan::mantel()).
  New function trajectoryWindowCorrelation() to calculate it on moving
  windows.

## ecotraj 1.2.2

CRAN release: 2026-06-18

- New function averageTrajectories() to average trajectories (or cycles)

## ecotraj 1.2.1

- When using trajectoryDistances with “cycles” objects the elements to
  be compared are cycles and dates are used for time comparison.
- Bug correction in extractCycles() by N. Djeghri

## ecotraj 1.2.0

CRAN release: 2025-11-11

- New functions trajectoryConvergencePlot() and cycleShiftArrows() by N.
  Djeghri
- New functions trajectoryCorrespondence(), trajectoryRMA() and
  trajectoryRMAPlot() by N. Djeghri
- Dependency from MannKendall package removed. Now the Mann-Kendall test
  is performed by calls to cor.test(method = “kendall”)

## ecotraj 1.1.1

CRAN release: 2025-08-28

- Trajectory subsetting according to time window limits
- Bug correction in trajectory definition (missing surveys but existing
  times)
- Bug correction in trajectory asymmetric tests (where done as symmetric
  previously)

## ecotraj 1.1.0

CRAN release: 2025-05-05

- New functions is.metric() and is.synchronous().
- Update of function trajectoryInternalVariation() (former
  trajectoryVariability()).
- New function dynamicVariation().
- New function variationDecomposition() for synchronous trajectories.
- New function interpolateTrajectories() for interpolation to given
  times.
- Function trajectoryConvergence() modified to allow a global
  convergence test (type = “multiple”).

## ecotraj 1.0.0

CRAN release: 2025-04-17

- Trajectory data structures have been introduced.
- New functions for cyclical trajectory analysis (Djeghri et al, 2026).
- New ETA metrics trajectoryVariability() and trajectorySpeeds().
- Permutational test added for trajectoryDirectionality().
- New function trajectoryMetrics() for evaluation of multiple metrics.
- New function trajectoryWindowMetrics() for metrics evaluated over
  moving windows.
- New function trajectoryShifts() to compare trajectories that are
  similar in shape but differ in speed.
- New dissimilarity metric for trajectories, taking into account
  differences in time.

## ecotraj 0.2.1

- Update of function ‘centerTrajectories’ to add flexibility in
  trajectory centroid definition.
- New vignette to illustrate centering.
- Improvement of trajectoryProjection() to return relative position
  within selected segments, also when orthogonal projection does not
  exist.

## ecotraj 0.2.0

- New function ‘smoothTrajectories’ added.
- Update of vignette ‘Introduction to to Ecological Trajectory Analysis
  (ETA)’.
- Correction of squared distances to centroid (GitHub issue
  [\#3](https://github.com/emf-creaf/ecotraj/issues/3)).
- EQA between individual states and dynamic envelopes (experimental).
