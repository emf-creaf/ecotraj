#' Trajectory Mantel correlation
#'
#' Assesses the correlation between the ecological state distances of two trajectory objects
#' describing the same ecological states in different multivariate spaces, by means of a Mantel test. If the trajectory objects contain a single trajectory,
#' then the correlation will assess correspondence in trajectory shape between the two spaces. If the trajectory objects contain more than one trajectory, then the test evaluates the correspondence in trajectory shape and location between the two spaces.
#'
#' @param x,y Objects of class \code{\link{trajectories}} describing the same set of ecological states (i.e. same sites and surveys),
#' but (normally) using two different multivariate spaces.
#' @param method Correlation method, passed to \code{\link[vegan]{mantel}} (either \code{"pearson"}, \code{"spearman"} or \code{"kendall"}).
#' @param permutations Number of permutations in the Mantel test, passed to \code{\link[vegan]{mantel}}.
#' @param bandwidth Bandwidth of the moving windows. Depending on \code{type}, it is expressed in number of surveys or in units of time.
#' @param type A string, either \code{"surveys"} or \code{"times"}, indicating how moving windows are defined.
#' @param ... Additional arguments passed to \code{\link[vegan]{mantel}}.
#'
#' @returns
#' Function \code{trajectoryCorrelation} returns an object of class \code{mantel}, as returned by function \code{\link[vegan]{mantel}}, including the Mantel statistic (\code{statistic})
#' and its permutation significance (\code{signif}).
#'
#' Function \code{trajectoryWindowCorrelation} returns a data frame with one row per window midpoint and the following columns:
#' \itemize{
#'   \item{\code{midpoint}: Survey (if \code{type = "surveys"}) or time (if \code{type = "times"}) at the center of the window.}
#'   \item{\code{t_start}, \code{t_end}: Minimum and maximum time of the ecological states included in the window.}
#'   \item{\code{n}: Number of ecological states included in the window.}
#'   \item{\code{statistic}: Mantel correlation statistic.}
#'   \item{\code{p.value}: Permutation significance of the Mantel statistic.}
#' }
#'
#' @details
#' Ecological states of \code{x} and \code{y} are matched using the combination of sites and surveys in their metadata, so that
#' both objects can have states in a different order. An error is raised if the two objects do not contain the same set of
#' (site, survey) combinations.
#'
#' Function \code{trajectoryWindowCorrelation} calculates the Mantel correlation on moving windows. One window is defined for each
#' unique survey (if \code{type = "surveys"}) or unique time (if \code{type = "times"}) in \code{x}, and includes the ecological states of
#' \emph{all} trajectories whose survey (or time) differs from the window midpoint by at most \code{bandwidth}. Hence, when the trajectory objects contain more than one trajectory,
#' the windowed correlation evaluates the correspondence in shape and location of trajectories between the two spaces along time.
#' Windows with less than three ecological states yield missing values.
#'
#' @seealso \code{\link[vegan]{mantel}}, \code{\link{defineTrajectories}}
#'
#' @importFrom vegan mantel
#' @export
#' @examples
#' #Description of entities (sites) and surveys
#' entities <- c("1","1","1","2","2","2","3","3","3")
#' surveys <- c(1,2,3,1,2,3,1,2,3)
#'
#' #Two raw data tables describing the same states
#' xy1 <- cbind(c(0,0,0,0.5,0.5,1,1,1.2,1.5),
#'              c(0,1,2,0,1,2,0,0.5,1))
#' xy2 <- xy1 + matrix(c(0.1,-0.2,0.1,0,0.2,-0.1,0.1,0,-0.1,
#'                       0,0.1,-0.1,0.2,0,0.1,-0.2,0.1,0), ncol = 2)
#'
#' # Defines trajectories
#' x1 <- defineTrajectories(dist(xy1), entities, surveys)
#' x2 <- defineTrajectories(dist(xy2), entities, surveys)
#'
#' # Mantel correlation between state distances
#' trajectoryCorrelation(x1, x2)
#'
#' # Mantel correlation in moving windows of +/- 1 survey
#' trajectoryWindowCorrelation(x1, x2, bandwidth = 1, permutations = 99)
trajectoryCorrelation <- function(x, y, method = "pearson", permutations = 999, ...) {
  x <- .dropReference(x)
  y <- .dropReference(y)
  dy <- .alignTrajectoryStates(x, y)
  return(mantel(x$d, as.dist(dy), method = method, permutations = permutations, ...))
}

#' @rdname trajectoryCorrelation
#' @export
trajectoryWindowCorrelation <- function(x, y, bandwidth, type = "surveys", method = "pearson", permutations = 999, ...) {
  x <- .dropReference(x)
  y <- .dropReference(y)
  dy <- .alignTrajectoryStates(x, y)
  type <- match.arg(type, c("surveys", "times"))
  if(!is.numeric(bandwidth)) stop("'bandwidth' should be an numeric value")
  if(length(bandwidth)>1) stop("'bandwidth' should be a single number")
  if(type=="surveys") {
    if(bandwidth<1) stop("'bandwidth' should be at least 1")
    bandwidth <- as.integer(bandwidth)
    position <- x$metadata$surveys
  } else {
    if(bandwidth<=0) stop("'bandwidth' should be larger than 0")
    position <- x$metadata$times
  }
  times <- x$metadata$times
  dx <- as.matrix(x$d)

  midpoints <- sort(unique(position))
  df <- data.frame(midpoint = midpoints, t_start = NA, t_end = NA, n = NA,
                   statistic = NA, p.value = NA)
  for(i in seq_along(midpoints)) {
    sel <- abs(position - midpoints[i]) <= bandwidth
    df$n[i] <- sum(sel)
    df$t_start[i] <- min(times[sel])
    df$t_end[i] <- max(times[sel])
    if(sum(sel) > 2) {
      mt <- mantel(as.dist(dx[sel, sel]), as.dist(dy[sel, sel]),
                   method = method, permutations = permutations, ...)
      df$statistic[i] <- mt$statistic
      df$p.value[i] <- mt$signif
    }
  }
  return(df)
}

# Returns the distance matrix of 'y' with states ordered as in 'x'
.alignTrajectoryStates <- function(x, y) {
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  if(!inherits(y, "trajectories")) stop("'y' should be of class `trajectories`")
  key_x <- paste(x$metadata$sites, x$metadata$surveys, sep = "_")
  key_y <- paste(y$metadata$sites, y$metadata$surveys, sep = "_")
  if(length(key_x) != length(key_y)) stop("'x' and 'y' must contain the same number of ecological states")
  if(any(duplicated(key_x)) || any(duplicated(key_y))) stop("Combinations of sites and surveys must be unique in 'x' and 'y'")
  ord <- match(key_x, key_y)
  if(any(is.na(ord))) stop("'x' and 'y' must contain the same combinations of sites and surveys")
  return(as.matrix(y$d)[ord, ord, drop = FALSE])
}
