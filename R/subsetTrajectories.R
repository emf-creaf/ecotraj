#' Trajectory subsetting
#' 
#' Subsets data structures for trajectory analysis
#'
#' @param x An object of class \code{trajectories} (or its children subclasses \code{fd.trajectories} or \code{cycles})
#' @param site_selection A character vector indicating the subset of entity (site) trajectories to be selected (if NULL, all sites are included).  
#' @param subtrajectory_selection A character vector indicating the subset of cycles or fixed date trajectories to be selected (only used when \code{x} is of class \code{fd.trajectories} or \code{cycles}).
#' @param survey_selection An integer vector indicating the subset of surveys to be included (if NULL, all surveys are included).
#' @param window_selection An ordered pair of time values (e.g. \code{c(lower, upper)}) to subset the observations to a time window.
#' @param drop_reference A boolean flag to indicate whether reference points (see \code{reference} in \code{\link{defineTrajectories}}) should be dropped (from both \code{metadata} and \code{d}). If \code{FALSE}, reference points are kept irrespective of the other selection criteria.
#'
#' @returns An object (list) of class \code{trajectories} (or its children subclasses \code{fd.trajectories} or \code{cycles}), depending on the input.
#' @details
#' When using function \code{subsetTrajectories} on cycles or fixed-date trajectories then the parameter \code{site_selection} applies to sites 
#' (hence allows selecting multiple cycles or fixed-date trajectories). Specific cycles or fixed-date trajectories can be selected using \code{trajectory_selection}.
#' 
#' Reference points, if present in \code{x}, are dropped by default, so that the result can be used in trajectory analysis functions. 
#' Selection criteria (sites, subtrajectories, surveys and time windows) only apply to trajectory states.
#' 
#' @seealso \code{\link{defineTrajectories}}, \code{\link{trajectoryCyclical}}
#' @export
#' @examples 
#' #Description of entities surveys and times
#' entities <- c("1","1","1","2","2","2")
#' surveys <- c(1,2,3,1,2,3)
#' times <- c(10, 20, 35, 10, 20, 35)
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
#' x <- defineTrajectories(d, entities, surveys, times = times)
#' x
#' 
#' # Extracts (subset) second trajectory
#' x_2 <- subsetTrajectories(x, "2")
#' x_2
#' 
#' # Extracts window corresponding to observation times 20, 35
#' x_3 <- subsetTrajectories(x, window_selection = c(20, 35))
#' x_3
#' 
#' # Trajectories with a reference point
#' x_ref <- defineTrajectories(dist(rbind(xy, c(0.25, 2.5))), c(entities, NA), 
#'                             reference = c(rep(NA, 6), "Ref"))
#' # Drops the reference point (default)
#' subsetTrajectories(x_ref)
#' # Keeps the reference point
#' subsetTrajectories(x_ref, "2", drop_reference = FALSE)
subsetTrajectories<-function(x, site_selection = NULL, subtrajectory_selection = NULL, survey_selection = NULL, window_selection = NULL, drop_reference = TRUE) {
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  sites <- x$metadata$sites
  selection <- rep(TRUE, length(sites))
  if(!is.null(site_selection)) {
    if(!inherits(site_selection, "character")) stop("`site_selection` must be a character vector")
    if(!all(site_selection %in% sites)) stop("At least one element in `site_selection` is not a trajectory site.")
    selection <- selection & (sites %in% site_selection)
  }
  if(!is.null(subtrajectory_selection)) {
    if(!inherits(subtrajectory_selection, "character")) stop("`subtrajectory_selection` must be a character vector")
    if(inherits(x, "fd.trajectories")) {
      subtrajectories <- x$metadata$fdT
    } else if(inherits(x, "cycles")) {
      subtrajectories <- x$metadata$cycles
    } else if(inherits(x, "sections")) {
      subtrajectories <- x$metadata$sections
    } else {
      subtrajectories <- NULL
      warning("Parameter `subtrajectory_selection` was ignored.")
    }
    if(!is.null(subtrajectories)) {
      if(!all(subtrajectory_selection %in% subtrajectories)) stop("At least one element in `subtrajectory_selection` is not a cycle/fixed-date trajectory.")
      selection <- selection & (subtrajectories %in% subtrajectory_selection)
    }
  }
  if(!is.null(survey_selection)) {
    if(!is.numeric(survey_selection)) stop("`survey_selection` must be a numeric (integer) vector")
    selection <- selection & (x$metadata$surveys %in% as.integer(survey_selection))
  } 
  if(!is.null(window_selection)) {
    if(!is.numeric(window_selection) || (length(window_selection)!=2)) stop("`window_selection` must be a vector of two time values (lower, upper)")
    if(window_selection[1] >= window_selection[2]) stop("The first value of `window_selection` must be smaller than the second one")
    selection <- selection & ((x$metadata$times >= window_selection[1]) & (x$metadata$times <= window_selection[2]))
  }
  
  # Reference points are kept (irrespective of other criteria) or dropped
  if(!is.null(x$metadata$reference)) {
    isref <- !is.na(x$metadata$reference)
    selection[isref] <- !drop_reference
  }
  if(sum(selection)==0) stop("The selection criteria resulted in an empty set of ecological states")
  
  msel <- as.matrix(x$d)[selection, selection, drop = FALSE]
  rownames(msel) <- 1:nrow(msel)
  colnames(msel) <- 1:ncol(msel)
  dsel <- as.dist(msel)
  dfsel <- x$metadata[selection,]
  row.names(dfsel) <- 1:nrow(dfsel)
  if(!is.null(dfsel$reference) && all(is.na(dfsel$reference))) dfsel$reference <- NULL
  #Reorder surveys
  for(si in site_selection) {
    if(inherits(x, "fd.trajectories")) {
      sel <- which(dfsel$fdT == si) 
    } else if(inherits(x, "cycles")) {
      sel <- which(dfsel$cycles == si) 
    } else if(inherits(x, "sections")) {
      sel <- which(dfsel$sections == si) 
    } else {
      sel <- which(dfsel$sites == si) 
    }
    dfsel$surveys[sel] <- order(dfsel$surveys[sel])
  }
  l <- list(d = dsel, metadata = dfsel)
  class(l) <- class(x)
  return(l)
}

# Removes reference points (if any) from an object of class 'trajectories'
.dropReference <- function(x) {
  if(inherits(x, "trajectories") && !is.null(x$metadata$reference)) {
    isref <- !is.na(x$metadata$reference)
    interpolationInfo <- x$interpolationInfo
    x <- subsetTrajectories(x, drop_reference = TRUE)
    if(!is.null(interpolationInfo)) x$interpolationInfo <- interpolationInfo[!isref]
  }
  return(x)
}

# Removes values corresponding to reference points (if any) from a vector 'v' 
# with one value per ecological state of 'x' (vectors of other lengths are returned unchanged)
.dropReferenceValues <- function(x, v) {
  if(!is.null(v) && inherits(x, "trajectories") && !is.null(x$metadata$reference) && 
     length(v)==nrow(x$metadata)) {
    v <- v[is.na(x$metadata$reference)]
  }
  return(v)
}

# Indices of trajectory states ('traj') and reference points ('ref'), and reference labels
.referenceIndices <- function(x) {
  reference <- x$metadata$reference
  if(is.null(reference)) {
    return(list(traj = seq_len(nrow(x$metadata)), ref = integer(0), labels = character(0)))
  }
  ref <- which(!is.na(reference))
  return(list(traj = which(is.na(reference)), ref = ref, labels = reference[ref]))
}
