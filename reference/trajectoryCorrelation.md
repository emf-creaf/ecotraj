# Trajectory Mantel correlation

Assesses the correlation between the ecological state distances of two
trajectory objects describing the same ecological states in different
multivariate spaces, by means of a Mantel test. If the trajectory
objects contain a single trajectory, then the correlation will assess
correspondence in trajectory shape between the two spaces. If the
trajectory objects contain more than one trajectory, then the test
evaluates the correspondence in trajectory shape and location between
the two spaces.

## Usage

``` r
trajectoryCorrelation(x, y, method = "pearson", permutations = 999, ...)

trajectoryWindowCorrelation(
  x,
  y,
  bandwidth,
  type = "surveys",
  method = "pearson",
  permutations = 999,
  ...
)
```

## Arguments

- x, y:

  Objects of class
  [`trajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
  describing the same set of ecological states (i.e. same sites and
  surveys), but (normally) using two different multivariate spaces.

- method:

  Correlation method, passed to
  [`mantel`](https://vegandevs.github.io/vegan/reference/mantel.html)
  (either `"pearson"`, `"spearman"` or `"kendall"`).

- permutations:

  Number of permutations in the Mantel test, passed to
  [`mantel`](https://vegandevs.github.io/vegan/reference/mantel.html).

- ...:

  Additional arguments passed to
  [`mantel`](https://vegandevs.github.io/vegan/reference/mantel.html).

- bandwidth:

  Bandwidth of the moving windows. Depending on `type`, it is expressed
  in number of surveys or in units of time.

- type:

  A string, either `"surveys"` or `"times"`, indicating how moving
  windows are defined.

## Value

Function `trajectoryCorrelation` returns an object of class `mantel`, as
returned by function
[`mantel`](https://vegandevs.github.io/vegan/reference/mantel.html),
including the Mantel statistic (`statistic`) and its permutation
significance (`signif`).

Function `trajectoryWindowCorrelation` returns a data frame with one row
per window midpoint and the following columns:

- `midpoint`: Survey (if `type = "surveys"`) or time (if
  `type = "times"`) at the center of the window.

- `t_start`, `t_end`: Minimum and maximum time of the ecological states
  included in the window.

- `n`: Number of ecological states included in the window.

- `statistic`: Mantel correlation statistic.

- `p.value`: Permutation significance of the Mantel statistic.

## Details

Ecological states of `x` and `y` are matched using the combination of
sites and surveys in their metadata, so that both objects can have
states in a different order. An error is raised if the two objects do
not contain the same set of (site, survey) combinations.

Function `trajectoryWindowCorrelation` calculates the Mantel correlation
on moving windows. One window is defined for each unique survey (if
`type = "surveys"`) or unique time (if `type = "times"`) in `x`, and
includes the ecological states of *all* trajectories whose survey (or
time) differs from the window midpoint by at most `bandwidth`. Hence,
when the trajectory objects contain more than one trajectory, the
windowed correlation evaluates the correspondence in shape and location
of trajectories between the two spaces along time. Windows with less
than three ecological states yield missing values.

## See also

[`mantel`](https://vegandevs.github.io/vegan/reference/mantel.html),
[`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)

## Examples

``` r
#Description of entities (sites) and surveys
entities <- c("1","1","1","2","2","2","3","3","3")
surveys <- c(1,2,3,1,2,3,1,2,3)

#Two raw data tables describing the same states
xy1 <- cbind(c(0,0,0,0.5,0.5,1,1,1.2,1.5),
             c(0,1,2,0,1,2,0,0.5,1))
xy2 <- xy1 + matrix(c(0.1,-0.2,0.1,0,0.2,-0.1,0.1,0,-0.1,
                      0,0.1,-0.1,0.2,0,0.1,-0.2,0.1,0), ncol = 2)

# Defines trajectories
x1 <- defineTrajectories(dist(xy1), entities, surveys)
x2 <- defineTrajectories(dist(xy2), entities, surveys)

# Mantel correlation between state distances
trajectoryCorrelation(x1, x2)
#> 
#> Mantel statistic based on Pearson's product-moment correlation 
#> 
#> Call:
#> mantel(xdis = x$d, ydis = as.dist(dy), method = method, permutations = permutations) 
#> 
#> Mantel statistic r: 0.9319 
#>       Significance: 0.001 
#> 
#> Upper quantiles of permutations (null model):
#>   90%   95% 97.5%   99% 
#> 0.242 0.305 0.382 0.481 
#> Permutation: free
#> Number of permutations: 999
#> 

# Mantel correlation in moving windows of +/- 1 survey
trajectoryWindowCorrelation(x1, x2, bandwidth = 1, permutations = 99)
#> Set of permutations < 'minperm'. Generating entire set.
#> Set of permutations < 'minperm'. Generating entire set.
#>   midpoint t_start t_end n statistic p.value
#> 1        1       1     2 6 0.8419492    0.01
#> 2        2       1     3 9 0.9318839    0.01
#> 3        3       2     3 6 0.8879970    0.01
```
