
#Let's define our toy sampling times:
timesToy <- 0:30 #The sampling times of the time series
cycleDurationToy <- 10 #The duration of the cycles (i.e. the periodicity of the time series)
datesToy <- timesToy%%cycleDurationToy #The dates associated to each times

#And state where the sampling occurred, for now let's only use one site "A"
sitesToy <- rep(c("A"),length(timesToy))

#Then prepare some toy data:
#Prepare a noise and trend term to make the data more interesting
noise <- 0.05
trend <- 0.05

#Make cyclical data (note that we apply the trend only to x:
x <- sin((timesToy*2*pi)/cycleDurationToy)+rnorm(length(timesToy),mean=0,sd=noise)+trend*timesToy
y <- cos((timesToy*2*pi)/cycleDurationToy)+rnorm(length(timesToy),mean=0,sd=noise)
matToy <- cbind(x,y)

#And express it as a distance matrix (ETA is based on distances, increasing its generality)
dToy <- dist(matToy)

# Define cyclical trajectory
xToy <- defineTrajectories(dToy, sites = sitesToy, times = timesToy)

test_that("Fixed date trajectories can be build, subset and analyzed",{
  fdtrajToy <- extractFixedDateTrajectories(xToy,
                                            cycleDuration = cycleDurationToy)
  expect_s3_class(fdtrajToy, "fd.trajectories")
  expect_s3_class(subsetTrajectories(fdtrajToy, site_selection = "A"), "fd.trajectories")
  expect_s3_class(subsetTrajectories(fdtrajToy, subtrajectory_selection = "A_fdT_3"), "fd.trajectories")
  expect_s3_class(centerTrajectories(fdtrajToy), "fd.trajectories")
  expect_s3_class(smoothTrajectories(fdtrajToy), "fd.trajectories")
  expect_s3_class(trajectoryLengths(fdtrajToy), "data.frame")
  expect_s3_class(trajectorySpeeds(fdtrajToy), "data.frame")
  expect_type(trajectoryDirectionality(fdtrajToy), "double")
  expect_s3_class(trajectoryInternalVariation(fdtrajToy), "data.frame")
  expect_s3_class(trajectoryMetrics(fdtrajToy), "data.frame")
  expect_type(segmentDistances(fdtrajToy), "list")
  expect_s3_class(trajectoryDistances(fdtrajToy, distance.type = "Hausdorff"), "dist")
  expect_s3_class(trajectoryDistances(fdtrajToy, distance.type = "SPD"), "dist")
  expect_s3_class(trajectoryDistances(fdtrajToy, distance.type = "DSPD"), "dist")
  expect_s3_class(trajectoryDistances(fdtrajToy, distance.type = "TSPD"), "dist")
  expect_type(dynamicVariation(fdtrajToy, distance.type = "Hausdorff"), "list")
  expect_type(dynamicVariation(fdtrajToy, distance.type = "SPD"), "list")
  expect_type(dynamicVariation(fdtrajToy, distance.type = "DSPD"), "list")
  expect_type(dynamicVariation(fdtrajToy, distance.type = "TSPD"), "list")
})

test_that("Cycles can be build, subset and analyzed",{
  cycleToy <- extractCycles(xToy,
                            cycleDuration = cycleDurationToy)
  expect_s3_class(cycleToy, "cycles")
  expect_s3_class(subsetTrajectories(cycleToy, site_selection = "A"), "cycles")
  expect_s3_class(subsetTrajectories(cycleToy, subtrajectory_selection = "A_C3"), "cycles")
  expect_s3_class(centerTrajectories(cycleToy), "cycles")
  expect_s3_class(smoothTrajectories(cycleToy), "cycles")
  expect_s3_class(averageTrajectories(cycleToy), "cycles")
  expect_s3_class(trajectoryLengths(cycleToy), "data.frame")
  expect_s3_class(trajectorySpeeds(cycleToy), "data.frame")
  expect_warning(trajectoryMetrics(cycleToy))
  expect_s3_class(cycleMetrics(xToy,
                               cycleDuration = cycleDurationToy), "data.frame")
  expect_type(trajectoryDirectionality(cycleToy), "double")
  expect_s3_class(trajectoryInternalVariation(cycleToy), "data.frame")
  expect_type(segmentDistances(cycleToy), "list")
  expect_s3_class(trajectoryDistances(cycleToy, distance.type = "Hausdorff"), "dist")
  expect_s3_class(trajectoryDistances(cycleToy, distance.type = "SPD"), "dist")
  expect_s3_class(trajectoryDistances(cycleToy, distance.type = "DSPD"), "dist")
  expect_s3_class(trajectoryDistances(cycleToy, distance.type = "TSPD"), "dist")
  expect_type(dynamicVariation(cycleToy, distance.type = "Hausdorff"), "list")
  expect_type(dynamicVariation(cycleToy, distance.type = "SPD"), "list")
  expect_type(dynamicVariation(cycleToy, distance.type = "DSPD"), "list")
  expect_type(dynamicVariation(cycleToy, distance.type = "TSPD"), "list")
  
  expect_type(cycleConvexity(xToy, cycleDuration = cycleDurationToy), "double")
  expect_s3_class(cycleShifts(xToy, cycleDuration = cycleDurationToy), "data.frame")
  
  cycleToy_cent <- centerTrajectories(cycleToy,
                                      exclude = which(cycleToy$metadata$internal==FALSE))
  expect_s3_class(cycleToy_cent, "cycles")
  expect_s3_class(trajectoryDistances(cycleToy_cent), "dist")
})



# Cyclical trajectory with two reference points
refsToy <- rbind(c(0, 1), c(1.5, -1))
xToyRef <- defineTrajectories(dist(rbind(matToy, refsToy)),
                              sites = c(sitesToy, NA, NA),
                              times = c(timesToy, NA, NA),
                              reference = c(rep(NA, length(timesToy)), "Ref A", "Ref B"))

test_that("Cyclical functions drop reference points by default",{
  expect_equal(extractCycles(xToyRef, cycleDurationToy), extractCycles(xToy, cycleDurationToy))
  expect_equal(extractFixedDateTrajectories(xToyRef, cycleDurationToy), 
               extractFixedDateTrajectories(xToy, cycleDurationToy))
  # 'dates' can include values for reference points
  datesRef <- c(datesToy, NA, NA)
  expect_equal(extractCycles(xToyRef, cycleDurationToy, dates = datesRef), 
               extractCycles(xToy, cycleDurationToy, dates = datesToy))
  expect_equal(extractFixedDateTrajectories(xToyRef, cycleDurationToy, dates = datesRef), 
               extractFixedDateTrajectories(xToy, cycleDurationToy, dates = datesToy))
  expect_equal(cycleConvexity(xToyRef, cycleDurationToy, dates = datesRef), 
               cycleConvexity(xToy, cycleDurationToy, dates = datesToy))
  expect_equal(cycleShifts(xToyRef, cycleDurationToy, dates = datesRef), 
               cycleShifts(xToy, cycleDurationToy, dates = datesToy))
  expect_equal(cycleMetrics(xToyRef, cycleDurationToy, dates = datesRef), 
               cycleMetrics(xToy, cycleDurationToy, dates = datesToy))
})

test_that("Cycles and fixed date trajectories can keep reference points",{
  for(startdate in c(NA, 0.5)) { # 0.5 forces interpolation of cycle boundaries
    cyc <- extractCycles(xToyRef, cycleDurationToy, startdate = startdate, drop_reference = FALSE)
    cyc0 <- extractCycles(xToy, cycleDurationToy, startdate = startdate)
    n0 <- nrow(cyc0$metadata)
    expect_s3_class(cyc, "cycles")
    expect_equal(cyc$metadata$reference, c(rep(NA, n0), "Ref A", "Ref B"))
    expect_equal(cyc$metadata[1:n0, names(cyc0$metadata)], cyc0$metadata)
    expect_equal(as.matrix(cyc$d)[1:n0, 1:n0], as.matrix(cyc0$d), ignore_attr = TRUE)
    if(!is.null(cyc0$interpolationInfo)) expect_equal(cyc$interpolationInfo[1:n0], cyc0$interpolationInfo)
    # Other functions drop reference points
    expect_equal(trajectoryLengths(cyc), trajectoryLengths(cyc0))
    png(tempfile())
    pcoa <- cyclePCoA(cyc)
    pcoa0 <- cyclePCoA(cyc0)
    dev.off()
    # Reference points are added as last rows of the PCoA (external duplicates are excluded)
    expect_equal(nrow(pcoa$points), nrow(pcoa0$points) + 2)
    # Distances to reference points (including interpolated states) are exact Euclidean distances
    res <- trajectoryReferenceComparison(cyc)
    expect_equal(nrow(res$distances), n0)
    expect_named(res$distances, c(names(cyc0$metadata), "Ref A", "Ref B"))
    px <- approx(timesToy, matToy[,1], res$distances$times)$y
    py <- approx(timesToy, matToy[,2], res$distances$times)$y
    expect_equal(res$distances[["Ref A"]], sqrt((px - refsToy[1,1])^2 + (py - refsToy[1,2])^2))
    expect_equal(res$distances[["Ref B"]], sqrt((px - refsToy[2,1])^2 + (py - refsToy[2,2])^2))
    expect_equal(rowSums(res$memberships[, c("Ref A", "Ref B")]), rep(1, n0))
  }
  
  fd <- extractFixedDateTrajectories(xToyRef, cycleDurationToy, drop_reference = FALSE)
  fd0 <- extractFixedDateTrajectories(xToy, cycleDurationToy)
  n0 <- nrow(fd0$metadata)
  expect_s3_class(fd, "fd.trajectories")
  expect_equal(fd$metadata$reference, c(rep(NA, n0), "Ref A", "Ref B"))
  expect_equal(fd$metadata[1:n0, names(fd0$metadata)], fd0$metadata, ignore_attr = TRUE)
  expect_equal(as.matrix(fd$d)[1:n0, 1:n0], as.matrix(fd0$d), ignore_attr = TRUE)
  expect_equal(trajectoryLengths(fd), trajectoryLengths(fd0))
  png(tempfile())
  pcoa <- fixedDateTrajectoryPCoA(fd)
  dev.off()
  expect_equal(nrow(pcoa$points), n0 + 2)
  # Distances among PCoA coordinates (Euclidean data) reproduce input distances, including reference points
  expect_equal(as.vector(dist(pcoa$points)), as.vector(fd$d), tolerance = 1e-6)
  res <- trajectoryReferenceComparison(fd)
  expect_named(res$distances, c(names(fd0$metadata), "Ref A", "Ref B"))
  dfull <- as.matrix(xToyRef$d)
  expect_equal(res$distances[["Ref A"]], unname(dfull[match(fd0$metadata$times, timesToy), 32]))
})

test_that("Cyclical plots accept groups of reference points with group styles",{
  refsGrp <- rbind(c(0, 1), c(1.4, -1), c(1.6, -1), c(1.5, -0.8))
  xToyGrp <- defineTrajectories(dist(rbind(matToy, refsGrp)),
                                sites = c(sitesToy, rep(NA, 4)),
                                times = c(timesToy, rep(NA, 4)),
                                reference = c(rep(NA, length(timesToy)), "Ref A", rep("Ref B", 3)))
  cyc <- extractCycles(xToyGrp, cycleDurationToy, drop_reference = FALSE)
  fd <- extractFixedDateTrajectories(xToyGrp, cycleDurationToy, drop_reference = FALSE)
  png(tempfile())
  pcoa <- cyclePCoA(cyc, ref.col = c("Ref B" = "blue", "Ref A" = "darkgreen"), ref.pch = c(15, 17))
  pcoa_fd <- fixedDateTrajectoryPCoA(fd, ref.col = c("darkgreen", "blue"), ref.cex = 1.5)
  expect_error(cyclePCoA(cyc, ref.col = c("Ref A" = "red")))
  pcoa0 <- cyclePCoA(extractCycles(xToy, cycleDurationToy))
  dev.off()
  expect_equal(nrow(pcoa$points), nrow(pcoa0$points) + 4)
  res <- trajectoryReferenceComparison(cyc)
  expect_named(res$distances, c(names(cyc$metadata)[names(cyc$metadata) != "reference"], "Ref A", "Ref B"))
})

test_that("Cycles transformed with reference points keep them",{
  cyc <- extractCycles(xToyRef, cycleDurationToy, drop_reference = FALSE)
  for(f in c("averageTrajectories", "smoothTrajectories")) {
    out <- do.call(f, list(cyc, drop_reference = FALSE))
    out0 <- do.call(f, list(cyc))
    n0 <- nrow(out0$metadata)
    expect_s3_class(out, "cycles")
    expect_equal(out$metadata$reference, c(rep(NA, n0), "Ref A", "Ref B"))
    expect_equal(as.matrix(out$d)[1:n0, 1:n0], as.matrix(out0$d), ignore_attr = TRUE)
    png(tempfile())
    pcoa <- cyclePCoA(out)
    pcoa0 <- cyclePCoA(out0)
    dev.off()
    expect_equal(nrow(pcoa$points), nrow(pcoa0$points) + 2)
  }
  # Average cycle states are means of states with the same date
  avg <- averageTrajectories(cyc, drop_reference = FALSE)
  ia <- which(!is.na(avg$metadata$cycles))
  co <- t(sapply(avg$metadata$dates[ia], 
                 function(dd) colMeans(matToy[(timesToy %% cycleDurationToy)==dd & timesToy < 30, , drop = FALSE])))
  expect_equal(as.matrix(avg$d)[ia, nrow(avg$metadata) - 1], 
               sqrt(colSums((t(co) - refsToy[1,])^2)), ignore_attr = TRUE)
})
