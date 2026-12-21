# Trajectory definition

Defines data structures for trajectory analysis

## Usage

``` r
defineTrajectories(d, sites, surveys = NULL, times = NULL, reference = NULL)
```

## Arguments

- d:

  A symmetric [`matrix`](https://rdrr.io/r/base/matrix.html) or an
  object of class
  [`dist`](https://rpkgs.datanovia.com/factoextra/reference/dist.html)
  containing the distance values between pairs of ecological states..

- sites:

  A character vector indicating the ecological entity (site, individual,
  community) corresponding to each ecological state (other types are
  converted to character).

- surveys:

  An integer vector indicating the survey corresponding to each
  ecological state (only necessary when surveys are not in order and
  `times` is not provided).

- times:

  A numeric vector indicating survey times.

- reference:

  An optional vector (of length equal to the number of rows/columns in
  `d`) identifying isolated reference points (i.e. ecological states not
  belonging to any trajectory). `NA` (or empty string) values indicate
  trajectory states, whereas any other value indicates a reference point
  and is used as its label (e.g. in
  [`trajectoryPCoA`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)).
  If `NULL` (default), all ecological states are considered part of
  trajectories.

## Value

An object (list) of class `trajectories` with the following elements:

- `d`: An object of class
  [`dist`](https://rpkgs.datanovia.com/factoextra/reference/dist.html)
  containing relationships between ecological states

- `metadata`: A data frame describing trajectory states, with the
  following columns:

  - `sites`: A character vector indicating the ecological entity
    corresponding to each ecological state.

  - `surveys`: An integer vector indicating the survey corresponding to
    each ecological state.

  - `times`: A numeric vector indicating survey times.

  - `reference`: A character vector with labels for reference points and
    `NA` for trajectory states (only if `reference` is supplied).

## Details

If `surveys` is not provided, but `times` is available, surveys will be
taken as the order of times. Otherwise, `surveys` will be assumed to be
in order for all the occurrences of the same value of `sites`. If
`times` is not provided, then it is made equal to `surveys`. If
`reference` is supplied, the values of `sites`, `surveys` and `times`
corresponding to reference points are ignored and set to `NA` in the
output metadata. Reference points are only used for display and
comparison (see
[`trajectoryPCoA`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)
and
[`trajectoryReferenceComparison`](https://emf-creaf.github.io/ecotraj/reference/trajectoryReferenceComparison.md)):
trajectory analysis and transformation functions remove them from their
input (see also
[`subsetTrajectories`](https://emf-creaf.github.io/ecotraj/reference/subsetTrajectories.md)),
although some functions allow keeping them using argument
`drop_reference` (e.g.
[`extractCycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
or
[`smoothTrajectories`](https://emf-creaf.github.io/ecotraj/reference/transformTrajectories.md)).

## See also

[`subsetTrajectories`](https://emf-creaf.github.io/ecotraj/reference/subsetTrajectories.md)

## Examples

``` r
#Description of entities (sites) and surveys
entities <- c("1","1","1","2","2","2")
surveys <- c(1,2,3,1,2,3)
  
#Raw data table
xy<-matrix(0, nrow=6, ncol=2)
xy[2,2]<-1
xy[3,2]<-2
xy[4:6,1] <- 0.5
xy[4:6,2] <- xy[1:3,2]
xy[6,1]<-1

d <- dist(xy)

# Defines trajectories
x <- defineTrajectories(d, entities, surveys)
x
#> $d
#>          1        2        3        4        5
#> 2 1.000000                                    
#> 3 2.000000 1.000000                           
#> 4 0.500000 1.118034 2.061553                  
#> 5 1.118034 0.500000 1.118034 1.000000         
#> 6 2.236068 1.414214 1.000000 2.061553 1.118034
#> 
#> $metadata
#>   sites surveys times
#> 1     1       1     1
#> 2     1       2     2
#> 3     1       3     3
#> 4     2       1     1
#> 5     2       2     2
#> 6     2       3     3
#> 
#> attr(,"class")
#> [1] "trajectories" "list"        

# Defines trajectories with an additional reference point
xy_ref <- rbind(xy, c(0.25, 2.5))
entities_ref <- c(entities, NA)
surveys_ref <- c(surveys, NA)
reference <- c(rep(NA, 6), "Ref")
x_ref <- defineTrajectories(dist(xy_ref), entities_ref, surveys_ref, 
                            reference = reference)
x_ref$metadata
#>   sites surveys times reference
#> 1     1       1     1      <NA>
#> 2     1       2     2      <NA>
#> 3     1       3     3      <NA>
#> 4     2       1     1      <NA>
#> 5     2       2     2      <NA>
#> 6     2       3     3      <NA>
#> 7  <NA>      NA    NA       Ref
```
