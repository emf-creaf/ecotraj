# Transform trajectories

The following functions are provided to transform trajectories:

- Function `smoothTrajectories` performs multivariate smoothing on
  trajectory data using a Gaussian kernel.

- Function `centerTrajectories` shifts all trajectories to the center of
  the multivariate space and returns a modified distance matrix.

- Function `averageTrajectories` creates an "average" trajectory where
  the position of each observation is the average of the position of the
  corresponding observations of the input trajectories.

- Function `interpolateTrajectories` relocates trajectory ecological
  states to those corresponding to input times, via interpolation.

## Usage

``` r
smoothTrajectories(
  x,
  survey_times = NULL,
  kernel_scale = 1,
  fixed_endpoints = TRUE,
  drop_reference = TRUE
)

centerTrajectories(x, exclude = integer(0))

averageTrajectories(
  x,
  group = NULL,
  keep_members = FALSE,
  output_name = "average",
  drop_reference = TRUE
)

interpolateTrajectories(x, times, drop_reference = TRUE)
```

## Arguments

- x:

  An object of class
  [`trajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
  (or of a sub-class such as
  [`cycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)).
  Function `averageTrajectories` requires synchronous input
  trajectories.

- survey_times:

  A vector indicating the survey time for all surveys (if `NULL`, time
  between consecutive surveys is considered to be one)

- kernel_scale:

  Scale of the Gaussian kernel, related to survey times

- fixed_endpoints:

  A logical flag to force keeping the location of trajectory endpoints
  unmodified

- drop_reference:

  A boolean flag to indicate whether reference points (see `reference`
  in
  [`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md))
  should be dropped from the output of `smoothTrajectories`,
  `averageTrajectories` and `interpolateTrajectories` (see details).

- exclude:

  An integer vector indicating observations that are excluded from
  trajectory centroid computation. Note: for objects of class
  [`cycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md),
  `external` are excluded by default.

- group:

  Character vector of the sites (trajectories) to be averaged. If `NULL`
  all trajectories contribute to the average

- keep_members:

  Boolean flag to keep the group member trajectories in the result

- output_name:

  A string with the name for the average trajectory

- times:

  A numeric vector indicating new observation times for trajectories.
  Values should be comprised between time limits of the original
  trajectories.

## Value

A modified object of class
[`trajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md),
where distance matrix has been transformed. When calling
`interpolateTrajectories` and `averageTrajectories`, also the number of
observations and metadata is likely to be affected.

## Details

We recommend reading the article "Transforming trajectories" on the
package website prior to use these functions.

Details of calculations for trajectory centering are given in De Cáceres
et al (2019). Functions `centerTrajectories` and `averageTrajectories`
perform centering/averaging of trajectories using matrix algebra as
explained in Anderson (2017).

When using transformation functions on objects of class
[`cycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
or
[`fd.trajectories`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md),
the corresponding transformations are applied to trajectory subsections
(e.g. cycles) instead of being applied to the whole trajectory.

Reference points (see `reference` in
[`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md))
do not affect the transformation of trajectory states. Function
`centerTrajectories` always removes reference points, whereas functions
`smoothTrajectories`, `averageTrajectories` and
`interpolateTrajectories` remove them by default but keep them (at the
end of the output) if `drop_reference = FALSE`. In this case, distances
between reference points and transformed trajectory states are
recalculated (transformed states are weighted averages of original
trajectory states), whereas distances among reference points are not
modified.

## References

De Cáceres M, Coll L, Legendre P, Allen RB, Wiser SK, Fortin MJ, Condit
R & Hubbell S. (2019). Trajectory analysis in community ecology.
Ecological Monographs 89, e01350.

Anderson (2017). Permutational Multivariate Analysis of Variance
(PERMANOVA). Wiley StatsRef: Statistics Reference Online. 1-15. Article
ID: stat07841.

## See also

[`trajectoryPlot`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)
[`trajectoryMetrics`](https://emf-creaf.github.io/ecotraj/reference/trajectoryMetrics.md)
[`trajectoryComparison`](https://emf-creaf.github.io/ecotraj/reference/trajectoryComparison.md)

## Author

Miquel De Cáceres, CREAF

Nicolas Djeghri, UBO

## Examples

``` r
#Description of sites and surveys
sites <- c("1","1","1","1","2","2","2","2")
surveys <- c(1,2,3,4,1,2,3,4)

#Raw data table (plus two reference points)
xy <- cbind(c(0, 0.2, 0, 0.3, 1, 1.2, 1.1, 1.4),
            c(0, 1, 2, 3, 0, 1, 2, 3))
xy_ref <- rbind(xy, c(0.5, 3.5), c(0.5, -0.5))

#Define trajectories with reference points
x <- defineTrajectories(dist(xy_ref), c(sites, NA, NA), c(surveys, NA, NA),
                        reference = c(rep(NA, 8), "Ref 1", "Ref 2"))

#Smooth trajectories (reference points are dropped by default)
x_smooth <- smoothTrajectories(x)

#Smooth trajectories, keeping reference points
x_smooth_ref <- smoothTrajectories(x, drop_reference = FALSE)
trajectoryPCoA(x_smooth_ref, traj.colors = c("black", "red"))
#> Warning: only 8 of the first 9 eigenvalues are > 0


#Average trajectory, keeping members and reference points
x_avg <- averageTrajectories(x, keep_members = TRUE, drop_reference = FALSE)
trajectoryPCoA(x_avg, traj.colors = c("black", "red", "blue"))


#Interpolate trajectories, keeping reference points
x_int <- interpolateTrajectories(x, times = c(1.5, 2.5, 3.5), drop_reference = FALSE)
x_int$metadata
#>   sites surveys times reference
#> 1     1       1   1.5      <NA>
#> 2     1       2   2.5      <NA>
#> 3     1       3   3.5      <NA>
#> 4     2       1   1.5      <NA>
#> 5     2       2   2.5      <NA>
#> 6     2       3   3.5      <NA>
#> 7  <NA>      NA    NA     Ref 1
#> 8  <NA>      NA    NA     Ref 2
```
