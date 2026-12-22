library(ecotraj)

#Description of sites, surveys and times
sites <- c("1","1","1","2","2","2")
surveys<-c(1,2,3,1,2,3)
times <- c(1.2, 2.1, 3.3, 1.3, 2.0, 3.1)
times_perm <- c(1.2, 2.1, 3.3, 1.3, 3.1, 2.0) # Permutes 5 and 6
surveys_perm<-c(1,2,3,1,3,2)

#Raw data table
xy<-matrix(0, nrow=6, ncol=2)
xy[2,2]<-1
xy[3,2]<-2
xy[4:6,1] <- 0.5
xy[4:6,2] <- xy[1:3,2]
xy[6,1]<-1
xy_perm <- rbind(xy[1:4,], xy[6,], xy[5,])

d <- dist(xy)
d_perm <- dist(xy_perm)

test_that("Trajectories are well defined",{
  expect_s3_class(defineTrajectories(d, sites), "trajectories")
  expect_s3_class(defineTrajectories(d, sites, surveys), "trajectories")
  expect_s3_class(defineTrajectories(d, sites, surveys, times), "trajectories")
  expect_s3_class(defineTrajectories(d, sites, times = times), "trajectories")
  expect_s3_class(subsetTrajectories(defineTrajectories(d, sites, surveys, times), "2"), "trajectories")
  expect_s3_class(subsetTrajectories(defineTrajectories(d, sites, surveys, times), 
                                     site_selection = c("1", "2"), 
                                     survey_selection = c(1,3)), "trajectories")
  expect_s3_class(defineTrajectories(as.matrix(d), sites), "trajectories")
  expect_s3_class(defineTrajectories(as.matrix(d), sites, surveys), "trajectories")
  expect_s3_class(defineTrajectories(as.matrix(d), sites, surveys, times), "trajectories")
  expect_s3_class(defineTrajectories(as.matrix(d), sites, times = times), "trajectories")
  t <- defineTrajectories(as.matrix(d_perm), sites, times = times_perm)
  expect_equal(t$metadata$surveys, surveys_perm)
})


test_that("Trajectories are wrongly defined",{
  expect_error(defineTrajectories(d, sites[1:5]))
  expect_error(defineTrajectories(d, sites, surveys[1:5]))
  expect_error(defineTrajectories(d, sites, surveys, times[1:5]))
  expect_error(defineTrajectories(d, sites, as.character(surveys)))
  expect_error(defineTrajectories(d, sites, surveys, as.character(times)))
})

test_that("Trajectories can be transformed", {
  x <- defineTrajectories(d, sites, surveys)
  expect_s3_class(centerTrajectories(x),"trajectories")
  expect_s3_class(smoothTrajectories(x),"trajectories")
  expect_s3_class(averageTrajectories(x),"trajectories")
  expect_s3_class(averageTrajectories(x, keep_members=TRUE),"trajectories")
  expect_s3_class(interpolateTrajectories(x, c(1.5, 2.5)),"trajectories")
})


test_that("Trajectories can include reference points",{
  xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
  d_ref <- dist(xy_ref)
  reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
  x <- defineTrajectories(d_ref, c(sites, "R", "R"), c(surveys, 1, 2), c(times, 5, 6), reference = reference)
  expect_s3_class(x, "trajectories")
  expect_equal(x$metadata$reference, reference)
  expect_true(all(is.na(x$metadata[7:8, c("sites", "surveys", "times")])))
  expect_equal(x$metadata$surveys[1:6], surveys)
  # Missing values for reference points and imputation of surveys
  x2 <- defineTrajectories(d_ref, c(sites, NA, NA), reference = reference)
  expect_equal(x2$metadata$surveys[1:6], surveys)
  expect_true(all(is.na(x2$metadata$times[7:8])))
  x3 <- defineTrajectories(d_ref, c(sites, NA, NA), times = c(times, NA, NA), reference = reference)
  expect_equal(x3$metadata$surveys[1:6], surveys)
  # No reference column if reference is not supplied
  expect_null(defineTrajectories(d, sites)$metadata$reference)
  # Errors
  expect_error(defineTrajectories(d_ref, c(sites, NA, NA)))
  expect_error(defineTrajectories(d_ref, c(sites, NA, NA), reference = reference[1:7]))
})

test_that("Reference points can be dropped or kept when subsetting",{
  xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
  reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
  x <- defineTrajectories(dist(xy_ref), c(sites, NA, NA), times = c(times, NA, NA), reference = reference)
  x_drop <- subsetTrajectories(x)
  expect_equal(nrow(x_drop$metadata), 6)
  expect_equal(attr(x_drop$d, "Size"), 6)
  expect_null(x_drop$metadata$reference)
  expect_equal(as.vector(x_drop$d), as.vector(d))
  expect_s3_class(trajectoryLengths(x_drop), "data.frame")
  x_keep <- subsetTrajectories(x, drop_reference = FALSE)
  expect_equal(x_keep$metadata, x$metadata)
  x_keep2 <- subsetTrajectories(x, "2", window_selection = c(2, 4), drop_reference = FALSE)
  expect_equal(x_keep2$metadata$sites, c("2", "2", NA, NA))
  expect_equal(x_keep2$metadata$reference, c(NA, NA, "Ref 1", "Ref 2"))
  expect_equal(attr(x_keep2$d, "Size"), 4)
})

test_that("Analysis functions ignore reference points",{
  x <- defineTrajectories(d, sites, surveys, times)
  x_ref <- defineTrajectories(dist(rbind(xy, c(0.25, 2.5), c(1, 0))), c(sites, NA, NA), 
                              c(surveys, NA, NA), c(times, NA, NA),
                              reference = c(rep(NA, 6), "Ref 1", "Ref 2"))
  expect_equal(trajectoryLengths(x_ref), trajectoryLengths(x))
  expect_equal(trajectorySpeeds(x_ref), trajectorySpeeds(x))
  expect_equal(trajectoryAngles(x_ref), trajectoryAngles(x))
  expect_equal(trajectoryDirectionality(x_ref), trajectoryDirectionality(x))
  expect_equal(trajectoryInternalVariation(x_ref), trajectoryInternalVariation(x))
  expect_equal(trajectoryMetrics(x_ref), trajectoryMetrics(x))
  expect_equal(trajectoryWindowMetrics(x_ref, 1), trajectoryWindowMetrics(x, 1))
  expect_equal(segmentDistances(x_ref), segmentDistances(x))
  expect_equal(trajectoryDistances(x_ref), trajectoryDistances(x))
  expect_equal(trajectoryConvergence(x_ref), trajectoryConvergence(x))
  expect_equal(trajectoryShifts(x_ref), trajectoryShifts(x))
  expect_equal(dynamicVariation(x_ref), dynamicVariation(x))
  expect_equal(is.synchronous(x_ref), is.synchronous(x))
  xs <- defineTrajectories(d, sites, surveys)
  xs_ref <- subsetTrajectories(x_ref, drop_reference = FALSE)
  xs_ref$metadata$times <- xs_ref$metadata$surveys
  expect_equal(variationDecomposition(xs_ref), variationDecomposition(xs))
  expect_equal(centerTrajectories(x_ref), centerTrajectories(x))
  expect_equal(smoothTrajectories(x_ref), smoothTrajectories(x))
  expect_equal(averageTrajectories(xs_ref), averageTrajectories(xs))
  expect_equal(interpolateTrajectories(x_ref, c(1.5, 2.5)), interpolateTrajectories(x, c(1.5, 2.5)))
})

test_that("Trajectory states can be compared to reference points",{
  xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0), xy[2,])
  reference <- c(rep(NA, 6), "Ref 1", "Ref 2", "Ref 3")
  x_ref <- defineTrajectories(dist(xy_ref), c(sites, NA, NA, NA), c(surveys, NA, NA, NA), 
                              reference = reference)
  res <- trajectoryReferenceComparison(x_ref)
  expect_named(res, c("distances", "memberships"))
  expect_named(res$distances, c("sites", "surveys", "times", "Ref 1", "Ref 2", "Ref 3"))
  expect_equal(nrow(res$distances), 6)
  dref <- as.matrix(dist(xy_ref))[1:6, 7:9]
  expect_equal(unname(as.matrix(res$distances[, 4:6])), unname(dref))
  u <- as.matrix(res$memberships[, 4:6])
  expect_equal(unname(rowSums(u)), rep(1, 6))
  # State 2 coincides with Ref 3
  expect_equal(unname(u[2, ]), c(0, 0, 1))
  # Fuzzy C-means equation (m = 2) for state 1
  w <- 1/dref[1, ]^2
  expect_equal(unname(u[1, ]), unname(w/sum(w)))
  # Larger m gives fuzzier memberships
  u3 <- as.matrix(trajectoryReferenceComparison(x_ref, m = 3)$memberships[, 4:6])
  expect_true(max(u3[1, ]) < max(u[1, ]))
  # Errors
  expect_error(trajectoryReferenceComparison(d))
  expect_error(trajectoryReferenceComparison(defineTrajectories(d, sites)))
  expect_error(trajectoryReferenceComparison(x_ref, m = 1))
})

test_that("Reference points sharing a label are compared as a group (centroid)",{
  entities <- c("1","1","1","2","2","2")
  surveys <- c(1,2,3,1,2,3)
  xy <- cbind(c(0, 0, 0, 0.5, 0.5, 1), c(0, 1, 2, 0, 1, 2))
  # "Ref 1" is a single point; "Ref 2" is a group of three points
  grp <- rbind(c(0.9, -0.1), c(1.1, -0.1), c(1.2, 0.5))
  xy_ref <- rbind(xy, c(0.25, 2.5), grp)
  reference <- c(rep(NA, 6), "Ref 1", rep("Ref 2", 3))
  x_grp <- defineTrajectories(dist(xy_ref), c(entities, rep(NA, 4)), c(surveys, rep(NA, 4)),
                              reference = reference)
  # Labelled reference points are kept (and displayed) as separate points
  expect_equal(x_grp$metadata$reference, reference)
  res <- trajectoryReferenceComparison(x_grp)
  expect_named(res$distances, c("sites", "surveys", "times", "Ref 1", "Ref 2"))
  # Single point: distance to the point
  expect_equal(res$distances[["Ref 1"]], sqrt(colSums((t(xy) - c(0.25, 2.5))^2)))
  # Group: distance to the centroid (Euclidean distances)
  expect_equal(res$distances[["Ref 2"]], sqrt(colSums((t(xy) - colMeans(grp))^2)))
  # Same squared distances as compareToStateEnvelope()
  dg <- dist(rbind(xy, grp))
  attr(dg, "Labels") <- c(paste0("s", 1:6), paste0("r", 1:3))
  ce <- compareToStateEnvelope(dg, envelope = paste0("r", 1:3), distances_to_envelope = TRUE)
  expect_equal(res$distances[["Ref 2"]]^2, ce$SquaredDist[1:6])
  # Memberships from distances to centroids
  w <- 1/as.matrix(res$distances[, c("Ref 1", "Ref 2")])^2
  expect_equal(unname(as.matrix(res$memberships[, c("Ref 1", "Ref 2")])), unname(w/rowSums(w)))
  # State at the group centroid has full membership to the group
  x_c <- defineTrajectories(dist(rbind(xy[1:2,], colMeans(grp), c(0.25, 2.5), grp)),
                            c("1","1","1", rep(NA, 4)), c(1:3, rep(NA, 4)),
                            reference = c(NA, NA, NA, "Ref 1", rep("Ref 2", 3)))
  u <- trajectoryReferenceComparison(x_c)$memberships
  expect_equal(u[["Ref 2"]][3], 1, tolerance = 1e-6)
})

test_that("Plot styles of reference points are resolved per group",{
  groups <- c("Ref 1", "Ref 2", "Ref 3")
  expect_equal(ecotraj:::.refStyle("black", groups, "ref.col"), rep("black", 3))
  expect_equal(ecotraj:::.refStyle(c(15, 17), groups, "ref.pch"), c(15, 17, 15))
  expect_equal(ecotraj:::.refStyle(c("Ref 3" = "red", "Ref 1" = "blue", "Ref 2" = "green"), groups, "ref.col"),
               c("blue", "green", "red"))
  expect_error(ecotraj:::.refStyle(c("Ref 1" = "blue"), groups, "ref.col"), "ref.col")
  # Plots with groups of reference points
  entities <- c("1","1","1","2","2","2")
  surveys <- c(1,2,3,1,2,3)
  xy <- cbind(c(0, 0, 0, 0.5, 0.5, 1), c(0, 1, 2, 0, 1, 2))
  xy_grp <- rbind(xy, c(0.25, 2.5), c(0.9, -0.1), c(1.1, -0.1), c(1, 0.2))
  reference <- c(rep(NA, 6), "Ref 1", rep("Ref 2", 3))
  x_grp <- defineTrajectories(dist(xy_grp), c(entities, rep(NA, 4)), c(surveys, rep(NA, 4)),
                              reference = reference)
  png(tempfile())
  expect_no_error(trajectoryPlot(xy_grp, c(entities, rep(NA, 4)), c(surveys, rep(NA, 4)),
                                 reference = reference, ref.col = c("darkgreen", "blue"), ref.pch = c(15, 17)))
  pcoa <- trajectoryPCoA(x_grp, ref.col = c("Ref 2" = "blue", "Ref 1" = "darkgreen"), ref.cex = c(1, 1.5))
  expect_error(trajectoryPCoA(x_grp, ref.pch = c("Ref 1" = 15)))
  dev.off()
  expect_equal(nrow(pcoa$points), 10)
})

test_that("Transformation functions can keep reference points",{
  sites4 <- rep(c("1", "2"), each = 4)
  surveys4 <- rep(1:4, 2)
  xy4 <- cbind(c(0, 0.2, 0, 0.3, 1, 1.2, 1.1, 1.4), c(0, 1, 2, 3, 0, 1, 2, 3))
  R <- rbind(c(0.5, 3.5), c(0.5, -0.5))
  x <- defineTrajectories(dist(rbind(xy4, R)), c(sites4, NA, NA), c(surveys4, NA, NA),
                          reference = c(rep(NA, 8), "Ref 1", "Ref 2"))
  # Checks output with reference points against default output and exact coordinates of transformed states
  check_ref <- function(out, out0, coords) {
    m <- nrow(out0$metadata)
    D <- as.matrix(out$d)
    expect_equal(nrow(out$metadata), m + 2)
    expect_equal(D[1:m, 1:m], as.matrix(out0$d), ignore_attr = TRUE)
    expect_equal(out$metadata[1:m, names(out0$metadata)], out0$metadata, ignore_attr = TRUE)
    expect_equal(out$metadata$reference, c(rep(NA, m), "Ref 1", "Ref 2"))
    expect_equal(D[m + 1, m + 2], sqrt(sum((R[1,] - R[2,])^2)))
    expect_equal(D[1:m, m + 1:2], as.matrix(dist(rbind(coords, R)))[1:m, m + 1:2], ignore_attr = TRUE)
  }
  # Interpolation (linear in time)
  ti <- c(1.5, 2.5, 3.5)
  co <- do.call(rbind, lapply(c("1", "2"), function(s) cbind(approx(1:4, xy4[sites4==s, 1], ti)$y,
                                                         approx(1:4, xy4[sites4==s, 2], ti)$y)))
  check_ref(interpolateTrajectories(x, ti, drop_reference = FALSE), interpolateTrajectories(x, ti), co)
  # Averaging (mean coordinates of corresponding surveys)
  avg <- (xy4[1:4, ] + xy4[5:8, ])/2
  check_ref(averageTrajectories(x, drop_reference = FALSE), averageTrajectories(x), avg)
  check_ref(averageTrajectories(x, keep_members = TRUE, drop_reference = FALSE), 
            averageTrajectories(x, keep_members = TRUE), rbind(xy4, avg))
  # Smoothing (Gaussian-kernel weighted means, fixed endpoints)
  sm <- xy4
  for(s in 0:1) for(i in 2:3) {
    w <- exp(-((1:4) - i)^2/2)
    sm[s*4 + i, ] <- colSums((w/sum(w))*xy4[s*4 + 1:4, ])
  }
  check_ref(smoothTrajectories(x, drop_reference = FALSE), smoothTrajectories(x), sm)
  # Reference points are dropped by default (and always when centering)
  expect_null(smoothTrajectories(x)$metadata$reference)
  expect_null(centerTrajectories(x)$metadata$reference)
})
