#' Trajectory definition
#' 
#' Defines data structures for trajectory analysis
#'
#' @param d A symmetric \code{\link{matrix}} or an object of class \code{\link{dist}} containing the distance values between pairs of ecological states..
#' @param sites A character vector indicating the ecological entity (site, individual, community) corresponding to each ecological state (other types are converted to character).
#' @param surveys An integer vector indicating the survey corresponding to each ecological state (only necessary when surveys are not in order and \code{times} is not provided).
#' @param times A numeric vector indicating survey times.
#' @param reference An optional vector (of length equal to the number of rows/columns in \code{d}) identifying isolated reference points (i.e. ecological states not belonging to any trajectory). 
#' \code{NA} (or empty string) values indicate trajectory states, whereas any other value indicates a reference point and is used as its label (e.g. in \code{\link{trajectoryPCoA}}).
#' If \code{NULL} (default), all ecological states are considered part of trajectories.
#'
#' @returns An object (list) of class \code{trajectories} with the following elements:
#' \itemize{
#'    \item{\code{d}: An object of class \code{\link{dist}} containing relationships between ecological states}
#'    \item{\code{metadata}: A data frame describing trajectory states, with the following columns:
#'      \itemize{
#'        \item{\code{sites}: A character vector indicating the ecological entity corresponding to each ecological state.}
#'        \item{\code{surveys}: An integer vector indicating the survey corresponding to each ecological state.}
#'        \item{\code{times}: A numeric vector indicating survey times.}
#'        \item{\code{reference}: A character vector with labels for reference points and \code{NA} for trajectory states (only if \code{reference} is supplied).}
#'      } 
#'    }
#' }
#' 
#' @details
#' If \code{surveys} is not provided, but \code{times} is available, surveys will be taken as the order of times. Otherwise, \code{surveys} will be assumed to be in order for all the occurrences of the same value of \code{sites}.
#' If \code{times} is not provided, then it is made equal to \code{surveys}.
#' If \code{reference} is supplied, the values of \code{sites}, \code{surveys} and \code{times} corresponding to reference points are ignored and set to \code{NA} in the output metadata.
#' Reference points are only used for display and comparison (see \code{\link{trajectoryPCoA}} and \code{\link{trajectoryReferenceComparison}}): trajectory analysis and transformation functions remove them from their input (see also \code{\link{subsetTrajectories}}), 
#' although some functions allow keeping them using argument \code{drop_reference} (e.g. \code{\link{extractCycles}} or \code{\link{smoothTrajectories}}).
#'
#' @aliases trajectories
#' @seealso \code{\link{subsetTrajectories}}
#' @export
#' @examples 
#' #Description of entities (sites) and surveys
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
#' d <- dist(xy)
#' 
#' # Defines trajectories
#' x <- defineTrajectories(d, entities, surveys)
#' x
#' 
#' # Defines trajectories with an additional reference point
#' xy_ref <- rbind(xy, c(0.25, 2.5))
#' entities_ref <- c(entities, NA)
#' surveys_ref <- c(surveys, NA)
#' reference <- c(rep(NA, 6), "Ref")
#' x_ref <- defineTrajectories(dist(xy_ref), entities_ref, surveys_ref, 
#'                             reference = reference)
#' x_ref$metadata
defineTrajectories<-function(d, sites, surveys = NULL, times = NULL, reference = NULL) {
  # Check inputs
  if(!inherits(d,"dist") && !inherits(d, "matrix")) {
    stop("'d' should be of class `dist` or `matrix`")
  } else {
    if(inherits(d, "matrix")){
      if(nrow(d)!=ncol(d)) stop("Number of rows should be equal to number of columns in 'x'")
      d <- as.dist(d)
    } 
  }
  if(length(sites)!=nrow(as.matrix(d))) stop("'sites' needs to be of length equal to the number of rows/columns in d")
  if(!is.null(reference)) {
    if(length(reference)!=length(sites)) stop("'reference' needs to be of length equal to the number of rows/columns in d")
    reference <- as.character(reference)
    isref <- !is.na(reference) & reference != ""
    reference[!isref] <- NA
  } else {
    isref <- rep(FALSE, length(sites))
  }
  if(!is.null(times)) {
    if(length(sites)!=length(times)) stop("'sites' and 'times' need to be of the same length")
    if(!is.numeric(times)) stop("'times' should be a numeric vector")
  }
  # Values for reference points are ignored
  sites[isref] <- NA
  if(any(is.na(sites[!isref]))) stop("Missing values in 'sites' are only allowed for reference points")
  if(!is.null(times)) times[isref] <- NA
  if(!is.null(surveys)) {
    if(length(sites)!=length(surveys)) stop("'sites' and 'surveys' need to be of the same length")
    surveys[isref] <- NA
    if(!is.numeric(surveys)) stop("'surveys' should be a numeric vector of integers")
    if(!all(as.integer(surveys[!isref])==surveys[!isref])) stop("'surveys' should be a numeric vector of integers")
  }
  
  # Imputation of missing surveys and times
  if(is.null(surveys)) {
    if(!is.null(times)) { # If times is provided make surveys be the order of times
      surveys <- rep(NA, length(sites))
      for(s in unique(sites[!isref])) {
        sel <- which(sites==s)
        surveys[sel] <- order(times[sel])
      }
    } else { # Otherwise take surveys as the order of sites provided
      surveys <- rep(NA, length(sites))
      for(s in unique(sites[!isref])) {
        sel <- which(sites==s)
        surveys[sel] <- 1:length(sel)
      }
    }
  }
  if(is.null(times)) { # If times is not provided, make times equal to surveys
    times <- surveys
  }
  
  df <- data.frame(sites = as.character(sites),
                   surveys = as.integer(surveys),
                   times = as.numeric(times))
  if(any(isref)) df$reference <- reference
  
  l <- list(d = d, metadata = df)
  class(l) <- c("trajectories", "list")
  return(l)
}
