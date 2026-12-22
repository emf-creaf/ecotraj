# Comparison of trajectory states to reference points

Extracts the distances from each trajectory state to each of the
reference points (or groups of reference points) included in a
trajectory object, and calculates the fuzzy membership of trajectory
states to reference points (or groups).

## Usage

``` r
trajectoryReferenceComparison(x, m = 2)
```

## Arguments

- x:

  An object of class
  [`trajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
  including reference points (i.e. created using argument `reference` in
  [`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)).
  Cycles or fixed-date trajectories including reference points can also
  be used (see argument `drop_reference` in
  [`extractCycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
  and
  [`extractFixedDateTrajectories`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)).

- m:

  Fuzzy membership exponent (a number larger than 1). Larger values
  produce fuzzier memberships.

## Value

A list with the following elements:

- `distances`: A data frame with the metadata columns of `x` identifying
  trajectory states (e.g. `sites`, `surveys` and `times`, plus `cycles`,
  `dates` and `internal` in the case of cycles), followed by one column
  per reference label containing the distance from each trajectory state
  to the reference point (or to the centroid of the group of reference
  points sharing the label).

- `memberships`: A data frame with the same structure as `distances`,
  but containing fuzzy memberships of trajectory states to reference
  points or groups (memberships add up to one for each trajectory
  state).

## Details

When two or more reference points share the same label, they are
interpreted as a group (i.e. an envelope of reference states, see
[`compareToStateEnvelope`](https://emf-creaf.github.io/ecotraj/reference/referenceEnvelopes.md)),
and the distance to the group centroid is calculated instead of the
distances to each of its reference points. Since centroids are not
explicitly available, the squared distance between trajectory state
\\i\\ and the centroid \\c\\ of a group of \\r\\ reference points is
calculated from distances, as: \$\$d^2\_{ic} =
\frac{1}{r}\sum\_{j}{d^2\_{ij}} - V\$\$ where the sum is over the
reference points of the group and \\V =
\frac{1}{r^2}\sum\_{j\<k}{d^2\_{jk}}\\ is the variability of the group
(Sturbois et al. 2023). Negative values (which may arise when distances
are not Euclidean) are set to zero.

Fuzzy memberships are calculated using the membership equation of fuzzy
C-means applied to squared distances, i.e. the membership of trajectory
state \\i\\ to reference point \\j\\ is: \$\$u\_{ij} =
\frac{1}{\sum\_{k}{(d^2\_{ij}/d^2\_{ik})^{1/(m-1)}}}\$\$ where
\\d^2\_{ij}\\ is the squared distance between trajectory state \\i\\ and
reference point (or group centroid) \\j\\ and the sum is over all
reference points (or groups). A trajectory state that coincides with one
(or more) reference points (or group centroids) has membership one to it
(shared equally if it coincides with several).

In the case of cycles, ecological states at cycle boundaries are
included once per cycle (and may correspond to interpolated states), so
that the output includes column `internal` to distinguish internal from
external ecological states.

## References

Sturbois, A., De Cáceres, M., Bifolchi, A., Bioret, F., Boyé, A.,
Gauthier, O., Grall, J., Grémare, A., Labrune, C., Robert, A., Schaal,
G., Desroy, N. (2023). Ecological Quality Assessment: a general
multivariate framework to report the quality of ecosystems and their
dynamics with respect to reference conditions. Ecosphere 14: e4726.
https://doi.org/10.1002/ecs2.4726

## See also

[`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md),
[`trajectoryPCoA`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md),
[`extractCycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md),
[`compareToStateEnvelope`](https://emf-creaf.github.io/ecotraj/reference/referenceEnvelopes.md)

## Examples

``` r
#Description of entities and surveys
entities <- c("1","1","1","2","2","2")
surveys <- c(1,2,3,1,2,3)

#Raw data table
xy<-matrix(0, nrow=6, ncol=2)
xy[2,2]<-1
xy[3,2]<-2
xy[4:6,1] <- 0.5
xy[4:6,2] <- xy[1:3,2]
xy[6,1]<-1

# Add two reference points
xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
x_ref <- defineTrajectories(dist(xy_ref), c(entities, NA, NA), c(surveys, NA, NA),
                            reference = reference)

trajectoryPCoA(x_ref, traj.colors = c("black", "red"))


trajectoryReferenceComparison(x_ref)
#> $distances
#>   sites surveys times     Ref 1    Ref 2
#> 1     1       1     1 2.5124689 1.000000
#> 2     1       2     2 1.5206906 1.414214
#> 3     1       3     3 0.5590170 2.236068
#> 4     2       1     1 2.5124689 0.500000
#> 5     2       2     2 1.5206906 1.118034
#> 6     2       3     3 0.9013878 2.000000
#> 
#> $memberships
#>   sites surveys times      Ref 1      Ref 2
#> 1     1       1     1 0.13675214 0.86324786
#> 2     1       2     2 0.46376812 0.53623188
#> 3     1       3     3 0.94117647 0.05882353
#> 4     2       1     1 0.03809524 0.96190476
#> 5     2       2     2 0.35087719 0.64912281
#> 6     2       3     3 0.83116883 0.16883117
#> 

# Replace "Ref 2" by a group of three reference points (centroid at (1, 0))
xy_grp <- rbind(xy, c(0.25, 2.5), c(0.9, -0.1), c(1.1, -0.1), c(1, 0.2))
reference_grp <- c(rep(NA, 6), "Ref 1", "Ref 2", "Ref 2", "Ref 2")
x_grp <- defineTrajectories(dist(xy_grp), c(entities, rep(NA, 4)), c(surveys, rep(NA, 4)),
                            reference = reference_grp)
trajectoryReferenceComparison(x_grp)
#> $distances
#>   sites surveys times     Ref 1    Ref 2
#> 1     1       1     1 2.5124689 1.000000
#> 2     1       2     2 1.5206906 1.414214
#> 3     1       3     3 0.5590170 2.236068
#> 4     2       1     1 2.5124689 0.500000
#> 5     2       2     2 1.5206906 1.118034
#> 6     2       3     3 0.9013878 2.000000
#> 
#> $memberships
#>   sites surveys times      Ref 1      Ref 2
#> 1     1       1     1 0.13675214 0.86324786
#> 2     1       2     2 0.46376812 0.53623188
#> 3     1       3     3 0.94117647 0.05882353
#> 4     2       1     1 0.03809524 0.96190476
#> 5     2       2     2 0.35087719 0.64912281
#> 6     2       3     3 0.83116883 0.16883117
#> 

# Cyclical trajectory with two reference points
timesToy <- 0:30
xyToy <- cbind(sin((timesToy*2*pi)/10)+0.05*timesToy, 
               cos((timesToy*2*pi)/10))
xyToy_ref <- rbind(xyToy, c(0, 1), c(1.5, -1))
cyclicalToy <- defineTrajectories(dist(xyToy_ref), 
                                  sites = c(rep("A", 31), NA, NA),
                                  times = c(timesToy, NA, NA),
                                  reference = c(rep(NA, 31), "Ref A", "Ref B"))

# Extract cycles keeping reference points
cyclesToy <- extractCycles(cyclicalToy, cycleDuration = 10, 
                           drop_reference = FALSE)
res <- trajectoryReferenceComparison(cyclesToy)
head(res$memberships)
#>   sites cycles surveys times dates internal     Ref A      Ref B
#> 1     A   A_C1       1     0     0     TRUE 1.0000000 0.00000000
#> 2     A   A_C1       2     1     1     TRUE 0.9006000 0.09939998
#> 3     A   A_C1       3     2     2     TRUE 0.5475943 0.45240573
#> 4     A   A_C1       4     3     3     TRUE 0.1787003 0.82129971
#> 5     A   A_C1       5     4     4     TRUE 0.1225468 0.87745324
#> 6     A   A_C1       6     5     5     TRUE 0.2777778 0.72222222
```
