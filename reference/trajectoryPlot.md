# Trajectory plots

Set of plotting functions for Ecological Trajectory Analysis:

## Usage

``` r
trajectoryPCoA(
  x,
  traj.colors = NULL,
  axes = c(1, 2),
  survey.labels = FALSE,
  time.labels = FALSE,
  ref.pch = 19,
  ref.col = "black",
  ref.cex = 1,
  ...
)

trajectoryPlot(
  coords,
  sites,
  surveys = NULL,
  times = NULL,
  traj.colors = NULL,
  axes = c(1, 2),
  survey.labels = FALSE,
  time.labels = FALSE,
  reference = NULL,
  ref.pch = 19,
  ref.col = "black",
  ref.cex = 1,
  ...
)
```

## Arguments

- x:

  An object of class
  [`trajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md).

- traj.colors:

  A vector of colors (one per trajectory, reference points excluded). If
  `selection != NULL` the length of the color vector should be equal to
  the number of sites selected.

- axes:

  The pair of principal coordinates to be plotted.

- survey.labels:

  A boolean flag to indicate whether surveys should be added as text
  next to arrow endpoints

- time.labels:

  A boolean flag to indicate whether times should be added as text next
  to arrow endpoints

- ref.pch, ref.col, ref.cex:

  Symbol, color and size (also used for labels) of reference points.
  Values are recycled over reference labels (groups), in order of first
  appearance, or matched to labels if named.

- ...:

  Additional parameters for function
  [`arrows`](https://rdrr.io/r/graphics/arrows.html).

- coords:

  A data.frame or matrix where rows are ecological states and columns
  are coordinates in an arbitrary space

- sites:

  A vector indicating the site corresponding to each ecological state.

- surveys:

  A vector indicating the survey corresponding to each ecological state
  (only necessary when surveys are not in order).

- times:

  A numeric vector indicating survey times.

- reference:

  A vector of length equal to the number of rows in `coords`, with `NA`
  values for trajectory states and labels for reference points (see
  details). If `NULL` all rows are considered trajectory states.

## Value

Function `trajectoryPCoA` returns the result of calling
[`cmdscale`](https://rdrr.io/r/stats/cmdscale.html).

## Details

- Function `trajectoryPCoA` performs principal coordinates analysis
  ([`cmdscale`](https://rdrr.io/r/stats/cmdscale.html)) and draws
  trajectories in the ordination scatterplot.

- Function `trajectoryPlot` draws trajectories in a scatter plot
  corresponding to the input coordinates.

Both functions can display isolated reference points (e.g. reference
states or targets) in addition to trajectories. Reference points are
drawn as symbols with a text label, and they are not joined by arrows.
In `trajectoryPlot`, reference points are identified using argument
`reference`, a vector with one value per row of `coords`. In
`trajectoryPCoA`, they are identified using column `reference` in
`x$metadata`, which can be created using argument `reference` in
[`defineTrajectories`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
(reference points participate in the PCoA, since they are part of
`x$d`). In both cases, `NA` (or empty string) values indicate trajectory
states, whereas any other value indicates a reference point and is used
as its label. Values of `sites`, `surveys` and `times` for reference
points are ignored, and colors in `traj.colors` refer to trajectories
only. Reference points sharing the same label form a group (see
[`trajectoryReferenceComparison`](https://emf-creaf.github.io/ecotraj/reference/trajectoryReferenceComparison.md)):
they are drawn using the same symbol, color and size, and the label is
written once, at the mean position of the group points.

## References

De Cáceres M, Coll L, Legendre P, Allen RB, Wiser SK, Fortin MJ, Condit
R & Hubbell S. (2019). Trajectory analysis in community ecology.
Ecological Monographs 89, e01350.

## See also

[`trajectoryMetrics`](https://emf-creaf.github.io/ecotraj/reference/trajectoryMetrics.md),
[`transformTrajectories`](https://emf-creaf.github.io/ecotraj/reference/transformTrajectories.md),
[`cmdscale`](https://rdrr.io/r/stats/cmdscale.html),
[`cyclePCoA`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclicalPlots.md)

## Author

Miquel De Cáceres, CREAF

Anthony Sturbois, Vivarmor nature, Réserve Naturelle nationale de la
Baie de Saint-Brieuc

## Examples

``` r
#Description of sites and surveys
sites <- c("1","1","1","2","2","2")
surveys <- c(1,2,3,1,2,3)
  
#Raw data table
xy<-matrix(0, nrow=6, ncol=2)
xy[2,2]<-1
xy[3,2]<-2
xy[4:6,1] <- 0.5
xy[4:6,2] <- xy[1:3,2]
xy[6,1]<-1

#Define trajectory data
x <- defineTrajectories(dist(xy), sites, surveys)
  
#Draw trajectories using original coordinates
trajectoryPlot(xy, sites, surveys, 
               traj.colors = c("black","red"), lwd = 2)


#Draw trajectories in a PCoA
trajectoryPCoA(x, 
               traj.colors = c("black","red"), lwd = 2)   


#Add two reference points (NA values indicate trajectory states)
xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
sites_ref <- c(sites, NA, NA)
surveys_ref <- c(surveys, NA, NA)
reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
trajectoryPlot(xy_ref, sites_ref, surveys_ref, 
               traj.colors = c("black","red"), lwd = 2,
               reference = reference)


x_ref <- defineTrajectories(dist(xy_ref), sites_ref, surveys_ref, 
                            reference = reference)
trajectoryPCoA(x_ref, 
               traj.colors = c("black","red"), lwd = 2)


#Replace "Ref 2" by a group of three reference points, using different colors and symbols
xy_grp <- rbind(xy, c(0.25, 2.5), c(0.9, -0.1), c(1.1, -0.1), c(1, 0.2))
reference_grp <- c(rep(NA, 6), "Ref 1", "Ref 2", "Ref 2", "Ref 2")
trajectoryPlot(xy_grp, c(sites, rep(NA, 4)), c(surveys, rep(NA, 4)), 
               traj.colors = c("black","red"), lwd = 2,
               reference = reference_grp, 
               ref.col = c("Ref 1" = "darkgreen", "Ref 2" = "blue"), ref.pch = c(15, 17))

  
#Should give the same results if surveys are not in order 
#(here we switch surveys for site 2)
temp <- xy[5,]
xy[5,] <- xy[6,]
xy[6,] <- temp
surveys[5] <- 3
surveys[6] <- 2
  
trajectoryPlot(xy, sites, surveys, 
               traj.colors = c("black","red"), lwd = 2)   

 
x <- defineTrajectories(dist(xy), sites, surveys)
trajectoryPCoA(x, 
               traj.colors = c("black","red"), lwd = 2)   
```
