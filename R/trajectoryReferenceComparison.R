#' Comparison of trajectory states to reference points
#'
#' Extracts the distances from each trajectory state to each of the reference points (or groups of reference points) included in a trajectory object,
#' and calculates the fuzzy membership of trajectory states to reference points (or groups).
#'
#' @param x An object of class \code{\link{trajectories}} including reference points (i.e. created using argument \code{reference} in \code{\link{defineTrajectories}}). 
#' Cycles or fixed-date trajectories including reference points can also be used (see argument \code{drop_reference} in \code{\link{extractCycles}} and \code{\link{extractFixedDateTrajectories}}).
#' @param m Fuzzy membership exponent (a number larger than 1). Larger values produce fuzzier memberships.
#'
#' @returns A list with the following elements:
#' \itemize{
#'   \item{\code{distances}: A data frame with the metadata columns of \code{x} identifying trajectory states (e.g. \code{sites}, \code{surveys} and \code{times}, plus \code{cycles}, \code{dates} and \code{internal} in the case of cycles), followed by one column per reference label containing the distance from each trajectory state to the reference point (or to the centroid of the group of reference points sharing the label).}
#'   \item{\code{memberships}: A data frame with the same structure as \code{distances}, but containing fuzzy memberships of trajectory states to reference points or groups (memberships add up to one for each trajectory state).}
#' }
#'
#' @details
#' When two or more reference points share the same label, they are interpreted as a group (i.e. an envelope of reference states, see \code{\link{compareToStateEnvelope}}), 
#' and the distance to the group centroid is calculated instead of the distances to each of its reference points. 
#' Since centroids are not explicitly available, the squared distance between trajectory state \eqn{i} and the centroid \eqn{c} of a group of \eqn{r} reference points is calculated from distances, as:
#' \deqn{d^2_{ic} = \frac{1}{r}\sum_{j}{d^2_{ij}} - V}
#' where the sum is over the reference points of the group and \eqn{V = \frac{1}{r^2}\sum_{j<k}{d^2_{jk}}} is the variability of the group (Sturbois et al. 2023).
#' Negative values (which may arise when distances are not Euclidean) are set to zero.
#' 
#' Fuzzy memberships are calculated using the membership equation of fuzzy C-means applied to squared distances, i.e.
#' the membership of trajectory state \eqn{i} to reference point \eqn{j} is:
#' \deqn{u_{ij} = \frac{1}{\sum_{k}{(d^2_{ij}/d^2_{ik})^{1/(m-1)}}}}
#' where \eqn{d^2_{ij}} is the squared distance between trajectory state \eqn{i} and reference point (or group centroid) \eqn{j} and the sum is over all reference points (or groups).
#' A trajectory state that coincides with one (or more) reference points (or group centroids) has membership one to it (shared equally if it coincides with several).
#' 
#' In the case of cycles, ecological states at cycle boundaries are included once per cycle (and may correspond to interpolated states),
#' so that the output includes column \code{internal} to distinguish internal from external ecological states.
#'
#' @references
#' Sturbois, A., De \enc{Cáceres}{Caceres}, M., Bifolchi, A., Bioret, F., \enc{Boyé}{Boye}, A., Gauthier, O., Grall, J., \enc{Grémare}{Gremare}, A., Labrune, C., 
#' Robert, A., Schaal, G., Desroy, N. (2023). Ecological Quality Assessment: a general multivariate framework to report 
#' the quality of ecosystems and their dynamics with respect to reference conditions. Ecosphere 14: e4726. https://doi.org/10.1002/ecs2.4726
#' 
#' @seealso \code{\link{defineTrajectories}}, \code{\link{trajectoryPCoA}}, \code{\link{extractCycles}}, \code{\link{compareToStateEnvelope}}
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
#' # Replace "Ref 2" by a group of three reference points (centroid at (1, 0))
#' xy_grp <- rbind(xy, c(0.25, 2.5), c(0.9, -0.1), c(1.1, -0.1), c(1, 0.2))
#' reference_grp <- c(rep(NA, 6), "Ref 1", "Ref 2", "Ref 2", "Ref 2")
#' x_grp <- defineTrajectories(dist(xy_grp), c(entities, rep(NA, 4)), c(surveys, rep(NA, 4)),
#'                             reference = reference_grp)
#' trajectoryReferenceComparison(x_grp)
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
  refLabels <- reference[isref]
  refIDs <- unique(refLabels)

  # Squared distances from trajectory states (rows) to reference points (columns)
  dfull2 <- as.matrix(x$d)^2
  d2_tr <- dfull2[!isref, isref, drop = FALSE]
  d2_rr <- dfull2[isref, isref, drop = FALSE]

  # Squared distances from trajectory states to the centroid of each reference group 
  # (reference points sharing the same label), as in compareToStateEnvelope():
  # d2(i, c) = mean_j(d2(i, j)) - V, with V = sum_{j<k}(d2(j, k))/r^2 the group variability.
  # For a single reference point V = 0 and the distance to the point is returned.
  d2 <- matrix(0, nrow = nrow(d2_tr), ncol = length(refIDs))
  for(g in seq_along(refIDs)) {
    sel <- refLabels == refIDs[g]
    r <- sum(sel)
    var_g <- sum(d2_rr[sel, sel, drop = FALSE])/(2*r^2)
    d2[, g] <- rowMeans(d2_tr[, sel, drop = FALSE]) - var_g
  }
  # Negative values may arise for non-Euclidean distances
  d2[d2 < 0] <- 0
  dmat <- sqrt(d2)

  # Fuzzy C-means memberships using squared distances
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
