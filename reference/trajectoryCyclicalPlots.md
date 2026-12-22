# Cyclical trajectory plots

Plotting functions to display cycles and fixed-date trajectories in
Cyclical Ecological Trajectory Analysis:

- Function `cyclePCoA` removes unwanted points (see details) and
  performs principal coordinates analysis
  ([`cmdscale`](https://rdrr.io/r/stats/cmdscale.html)) and draws cycles
  in the ordination scatterplot.

- Function `fixedDateTrajectoryPCoA` performs principal coordinates
  analysis ([`cmdscale`](https://rdrr.io/r/stats/cmdscale.html)) and
  draws fixed date trajectories in the ordination scatterplot.

## Usage

``` r
cyclePCoA(
  x,
  centered = FALSE,
  sites.colors = NULL,
  cycles.colors = NULL,
  print.names = FALSE,
  print.init.points = FALSE,
  cex.init.points = 1,
  axes = c(1, 2),
  ref.pch = 19,
  ref.col = "black",
  ref.cex = 1,
  ...
)

fixedDateTrajectoryPCoA(
  x,
  fixedDates.colors = NULL,
  sites.lty = NULL,
  print.names = FALSE,
  add.cyclicalTrajectory = TRUE,
  axes = c(1, 2),
  ref.pch = 19,
  ref.col = "black",
  ref.cex = 1,
  ...
)
```

## Arguments

- x:

  The full output of function
  [`extractCycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
  or
  [`extractFixedDateTrajectories`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
  as appropriate, an object of class
  [`cycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
  or
  [`fd.trajectories`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md).

- centered:

  Boolean. Have the cycles been centered? Default to FALSE.

- sites.colors:

  The colors applied to the different sites. The cycles will be
  distinguished (old to recent) by increasingly lighter tones of the
  provided colors.

- cycles.colors:

  The colors applied to the different cycles. Not compatible with
  `sites.colors`.

- print.names:

  A boolean flag to indicate whether the names of cycles or fixed-date
  trajectories should be printed.

- print.init.points:

  A boolean flag to indicate whether an initial point at the start of
  cycles should be printed (useful to spot the start of cycles in graphs
  containing many trajectories).

- cex.init.points:

  The size of initial points.

- axes:

  The pair of principal coordinates to be plotted.

- ref.pch, ref.col, ref.cex:

  Symbol, color and size (also used for labels) of reference points (if
  any). Values are recycled over reference labels (groups), in order of
  first appearance, or matched to labels if named (see
  [`trajectoryPlot`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)).

- ...:

  Additional parameters for function
  [`arrows`](https://rdrr.io/r/graphics/arrows.html).

- fixedDates.colors:

  The colors applied to the different fixed dates trajectories. Defaults
  to a simple RGB circular color palette.

- sites.lty:

  The line type for the different sites (see
  [`par`](https://rdrr.io/r/graphics/par.html), `"lty"`).

- add.cyclicalTrajectory:

  A boolean flag to indicate whether the original cyclical trajectory
  should also be drawn as background.

## Value

Functions `cyclePCoA` and `fixedDateTrajectoryPCoA` return the results
of calling of [`cmdscale`](https://rdrr.io/r/stats/cmdscale.html) (where
reference points, if any, are the last rows of the ordination
coordinates).

## Details

The functions `cyclePCoA` and `fixedDateTrajectoryPCoA` give adapted
graphical representation of cycles and fixed-date trajectories using
principal coordinate analysis (PCoA, see
[`cmdscale`](https://rdrr.io/r/stats/cmdscale.html)). Function
`cyclePCoA` handles external and potential interpolated ecological
states so that they are correctly taken in account in PCoA (i.e.
avoiding duplication, and reducing the influence of interpolated
ecological states as much as possible). In case of centered cycles, the
influence of these ecological states will grow as they will not
correspond to duplications anymore. In case of centered cycles, the
intended use is to set the parameter `centered` to `TRUE`.

If cycles or fixed-date trajectories include reference points (i.e. if
they were obtained using `drop_reference = FALSE` in
[`extractCycles`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)
or
[`extractFixedDateTrajectories`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md)),
reference points are included in the PCoA and displayed as symbols with
their labels (see also
[`trajectoryPCoA`](https://emf-creaf.github.io/ecotraj/reference/trajectoryPlot.md)).

## References

Djeghri N, Sturbois A, Hélaouët P, Geissmann Q, Rimmelin-Maury P, Boyé
A, Gauthier O, De Cáceres M (2026). Going round in cycles but going
somewhere: Deciphering cyclical dynamics using Ecological Trajectory
Analysis. Ecological Monographs 96(2), e70058.

## See also

[`trajectoryCyclical`](https://emf-creaf.github.io/ecotraj/reference/trajectoryCyclical.md),
[`cmdscale`](https://rdrr.io/r/stats/cmdscale.html),
[`cycleShiftArrows`](https://emf-creaf.github.io/ecotraj/reference/cycleShiftArrows.md)

## Author

Nicolas Djeghri, UBO

Miquel De Cáceres, CREAF

## Examples

``` r
#First build a toy dataset with:
#The sampling times of the time series
timesToy <- 0:30 

#The duration of the cycles (i.e. the periodicity of the time series)
cycleDurationToy <- 10 

#The sites sampled (only one named "A")
sitesToy <- rep(c("A"),length(timesToy)) 

#And prepare a trend term
trend <- 0.05

#Build cyclical data (note that we apply the trend only to x):
x <- sin((timesToy*2*pi)/cycleDurationToy)+trend*timesToy
y <- cos((timesToy*2*pi)/cycleDurationToy)
matToy <- cbind(x,y)

#And express it as distances:
dToy <- dist(matToy)

#Make it an object of class trajectory:
cyclicalTrajToy <- defineTrajectories(d = dToy,
                                      sites = sitesToy,
                                      times = timesToy)

#And extract the cycles and fixed date trajectories:
cyclesToy <- extractCycles(x = cyclicalTrajToy,
                           cycleDuration = cycleDurationToy)
fdTrajToy <- extractFixedDateTrajectories(x = cyclicalTrajToy,
                                          cycleDuration = cycleDurationToy)

#CETA plotting functions:
cyclePCoA(cyclesToy)

fixedDateTrajectoryPCoA(fdTrajToy)


#After centering of cycles, set  parameter centered to TRUE in cyclePCoA():
cent_cyclesToy <- centerTrajectories(cyclesToy)
cyclePCoA(cent_cyclesToy, centered = TRUE)


#Cyclical trajectory with two reference points
cyclicalTrajToyRef <- defineTrajectories(d = dist(rbind(matToy, c(0, 1), c(1.5, -1))),
                                         sites = c(sitesToy, NA, NA),
                                         times = c(timesToy, NA, NA),
                                         reference = c(rep(NA, length(timesToy)), "Ref A", "Ref B"))

#Reference points are displayed if they are kept when extracting cycles
#or fixed date trajectories:
cyclePCoA(extractCycles(x = cyclicalTrajToyRef,
                        cycleDuration = cycleDurationToy,
                        drop_reference = FALSE))

fixedDateTrajectoryPCoA(extractFixedDateTrajectories(x = cyclicalTrajToyRef,
                                                     cycleDuration = cycleDurationToy,
                                                     drop_reference = FALSE))


```
