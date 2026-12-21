#' Comparison of trajectory states to reference points
#'
#' Extracts the distances from each trajectory state to each of the reference points included in a trajectory object,
#' and calculates the fuzzy membership of trajectory states to reference points.
#'
#' @param x An object of class \code{\link{trajectories}} including reference points (i.e. created using argument \code{reference} in \code{\link{defineTrajectories}}). 
#' Cycles or fixed-date trajectories including reference points can also be used (see argument \code{drop_reference} in \code{\link{extractCycles}} and \code{\link{extractFixedDateTrajectories}}).
#' @param m Fuzzy membership exponent (a number larger than 1). Larger values produce fuzzier memberships.
#'
#' @returns A list with the following elements:
#' \itemize{
#'   \item{\code{distances}: A data frame with the metadata columns of \code{x} identifying trajectory states (e.g. \code{sites}, \code{surveys} and \code{times}, plus \code{cycles}, \code{dates} and \code{internal} in the case of cycles), followed by one column per reference point (named using reference labels) containing the distance from each trajectory state to the reference point.}
#'   \item{\code{memberships}: A data frame with the same structure as \code{distances}, but containing fuzzy memberships of trajectory states to reference points (memberships add up to one for each trajectory state).}
#' }
#'
#' @details
#' Fuzzy memberships are calculated using the membership equation of fuzzy C-means applied to squared distances, i.e.
#' the membership of trajectory state \eqn{i} to reference point \eqn{j} is:
#' \deqn{u_{ij} = \frac{1}{\sum_{k}{(d^2_{ij}/d^2_{ik})^{1/(m-1)}}}}
#' where \eqn{d^2_{ij}} is the squared distance between trajectory state \eqn{i} and reference point \eqn{j} and the sum is over all reference points.
#' A trajectory state that coincides with one (or more) reference points has membership one to that reference point (shared equally if it coincides with several).
#' 
#' In the case of cycles, ecological states at cycle boundaries are included once per cycle (and may correspond to interpolated states),
#' so that the output includes column \code{internal} to distinguish internal from external ecological states.
#'
#' @seealso \code{\link{defineTrajectories}}, \code{\link{trajectoryPCoA}}, \code{\link{extractCycles}}
#' @export
#' @examples
#' #Description of entities and surveys
#' entities <- c("1","1","1","2","2","2")
#' surveys <- c(1,2,3,1,2,3)
#'
#' #Raw data table
#' xy<-matrix(0, nrow=6, ncol=2)
#' xy[2,2]<-1
#' xy[3,2]<-2
#' xy[4:6,1] <- 0.5
#' xy[4:6,2] <- xy[1:3,2]
#' xy[6,1]<-1
#'
#' # Add two reference points
#' xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
#' reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
#' x_ref <- defineTrajectories(dist(xy_ref), c(entities, NA, NA), c(surveys, NA, NA),
#'                             reference = reference)
#'
#' trajectoryPCoA(x_ref, traj.colors = c("black", "red"))
#'
#' trajectoryReferenceComparison(x_ref)
#' 
#' # Cyclical trajectory with two reference points
#' timesToy <- 0:30
#' xyToy <- cbind(sin((timesToy*2*pi)/10)+0.05*timesToy, 
#'                cos((timesToy*2*pi)/10))
#' xyToy_ref <- rbind(xyToy, c(0, 1), c(1.5, -1))
#' cyclicalToy <- defineTrajectories(dist(xyToy_ref), 
#'                                   sites = c(rep("A", 31), NA, NA),
#'                                   times = c(timesToy, NA, NA),
#'                                   reference = c(rep(NA, 31), "Ref A", "Ref B"))
#' 
#' # Extract cycles keeping reference points
#' cyclesToy <- extractCycles(cyclicalToy, cycleDuration = 10, 
#'                            drop_reference = FALSE)
#' res <- trajectoryReferenceComparison(cyclesToy)
#' head(res$memberships)
trajectoryReferenceComparison <- function(x, m = 2) {
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  if(!is.numeric(m) || length(m)!=1 || is.na(m) || m <= 1) stop("'m' should be a single number larger than 1")
  reference <- x$metadata$reference
  if(is.null(reference) || all(is.na(reference))) stop("'x' does not contain reference points (see argument 'reference' in defineTrajectories())")
  isref <- !is.na(reference)
  refIDs <- reference[isref]
  if(any(duplicated(refIDs))) stop("Reference point labels should be unique")

  # Distances from trajectory states (rows) to reference points (columns)
  dmat <- as.matrix(x$d)[!isref, isref, drop = FALSE]

  # Fuzzy C-means memberships using squared distances
  d2 <- dmat^2
  umat <- matrix(0, nrow = nrow(d2), ncol = ncol(d2))
  for(i in seq_len(nrow(d2))) {
    zero <- d2[i, ] == 0
    if(any(zero)) {
      umat[i, ] <- zero/sum(zero)
    } else {
      w <- d2[i, ]^(-1/(m-1))
      umat[i, ] <- w/sum(w)
    }
  }

  states <- x$metadata[!isref, names(x$metadata) != "reference", drop = FALSE]
  row.names(states) <- NULL
  colnames(dmat) <- refIDs
  colnames(umat) <- refIDs
  distances <- cbind(states, as.data.frame(dmat, optional = TRUE))
  memberships <- cbind(states, as.data.frame(umat, optional = TRUE))
  row.names(distances) <- NULL
  row.names(memberships) <- NULL
  return(list(distances = distances, memberships = memberships))
}
