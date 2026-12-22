#' Trajectory plots
#' 
#' Set of plotting functions for Ecological Trajectory Analysis:
#' 
#' \itemize{
#' \item{Function \code{trajectoryPCoA} performs principal coordinates analysis (\code{\link{cmdscale}}) and draws trajectories in the ordination scatterplot.}
#' \item{Function \code{trajectoryPlot} draws trajectories in a scatter plot corresponding to the input coordinates.}
#' }
#' 
#' @details
#' Both functions can display isolated reference points (e.g. reference states or targets) in addition to trajectories.
#' Reference points are drawn as symbols with a text label, and they are not joined by arrows.
#' In \code{trajectoryPlot}, reference points are identified using argument \code{reference}, a vector with one value per row of \code{coords}.
#' In \code{trajectoryPCoA}, they are identified using column \code{reference} in \code{x$metadata}, which can be created 
#' using argument \code{reference} in \code{\link{defineTrajectories}} (reference points participate in the PCoA, since they are part of \code{x$d}).
#' In both cases, \code{NA} (or empty string) values indicate trajectory states, whereas any other value indicates a reference point and is used as its label.
#' Values of \code{sites}, \code{surveys} and \code{times} for reference points are ignored, and colors in \code{traj.colors} refer to trajectories only.
#' Reference points sharing the same label form a group (see \code{\link{trajectoryReferenceComparison}}): they are drawn using the same symbol, color and size, 
#' and the label is written once, at the mean position of the group points.
#' 
#' @encoding UTF-8
#' @name trajectoryPlot
#' @aliases trajectoryPCoA trajectoryPlot
#' 
#' @param x An object of class \code{\link{trajectories}}.
#' 
#' @return 
#' Function \code{trajectoryPCoA} returns the result of calling \code{\link{cmdscale}}.
#' 
#' @author Miquel De \enc{Cáceres}{Caceres}, CREAF
#' @author Anthony Sturbois, Vivarmor nature, Réserve Naturelle nationale de la Baie de Saint-Brieuc
#' 
#' @references
#' De \enc{Cáceres}{Caceres} M, Coll L, Legendre P, Allen RB, Wiser SK, Fortin MJ, Condit R & Hubbell S. (2019). Trajectory analysis in community ecology. Ecological Monographs 89, e01350.
#' 
#' @seealso \code{\link{trajectoryMetrics}}, \code{\link{transformTrajectories}}, \code{\link{cmdscale}}, \code{\link{cyclePCoA}}
#' 
#' @examples 
#' #Description of sites and surveys
#' sites <- c("1","1","1","2","2","2")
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
#' #Define trajectory data
#' x <- defineTrajectories(dist(xy), sites, surveys)
#'   
#' #Draw trajectories using original coordinates
#' trajectoryPlot(xy, sites, surveys, 
#'                traj.colors = c("black","red"), lwd = 2)
#' 
#' #Draw trajectories in a PCoA
#' trajectoryPCoA(x, 
#'                traj.colors = c("black","red"), lwd = 2)   
#' 
#' #Add two reference points (NA values indicate trajectory states)
#' xy_ref <- rbind(xy, c(0.25, 2.5), c(1, 0))
#' sites_ref <- c(sites, NA, NA)
#' surveys_ref <- c(surveys, NA, NA)
#' reference <- c(rep(NA, 6), "Ref 1", "Ref 2")
#' trajectoryPlot(xy_ref, sites_ref, surveys_ref, 
#'                traj.colors = c("black","red"), lwd = 2,
#'                reference = reference)
#' 
#' x_ref <- defineTrajectories(dist(xy_ref), sites_ref, surveys_ref, 
#'                             reference = reference)
#' trajectoryPCoA(x_ref, 
#'                traj.colors = c("black","red"), lwd = 2)
#' 
#' #Replace "Ref 2" by a group of three reference points, using different colors and symbols
#' xy_grp <- rbind(xy, c(0.25, 2.5), c(0.9, -0.1), c(1.1, -0.1), c(1, 0.2))
#' reference_grp <- c(rep(NA, 6), "Ref 1", "Ref 2", "Ref 2", "Ref 2")
#' trajectoryPlot(xy_grp, c(sites, rep(NA, 4)), c(surveys, rep(NA, 4)), 
#'                traj.colors = c("black","red"), lwd = 2,
#'                reference = reference_grp, 
#'                ref.col = c("Ref 1" = "darkgreen", "Ref 2" = "blue"), ref.pch = c(15, 17))
#'   
#' #Should give the same results if surveys are not in order 
#' #(here we switch surveys for site 2)
#' temp <- xy[5,]
#' xy[5,] <- xy[6,]
#' xy[6,] <- temp
#' surveys[5] <- 3
#' surveys[6] <- 2
#'   
#' trajectoryPlot(xy, sites, surveys, 
#'                traj.colors = c("black","red"), lwd = 2)   
#'  
#' x <- defineTrajectories(dist(xy), sites, surveys)
#' trajectoryPCoA(x, 
#'                traj.colors = c("black","red"), lwd = 2)   

#' @rdname trajectoryPlot
#' @param traj.colors A vector of colors (one per trajectory, reference points excluded). If \code{selection != NULL} the length of the color vector should be equal to the number of sites selected.
#' @param survey.labels A boolean flag to indicate whether surveys should be added as text next to arrow endpoints
#' @param time.labels A boolean flag to indicate whether times should be added as text next to arrow endpoints
#' @param axes The pair of principal coordinates to be plotted.
#' @param ref.pch,ref.col,ref.cex Symbol, color and size (also used for labels) of reference points. Values are recycled over reference labels (groups), in order of first appearance, or matched to labels if named.
#' @param ... Additional parameters for function \code{\link{arrows}}.
#' @export
trajectoryPCoA<-function(x, traj.colors = NULL, axes=c(1,2), 
                         survey.labels = FALSE, time.labels = FALSE, 
                         ref.pch = 19, ref.col = "black", ref.cex = 1, ...) {
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")

  d <- x$d
  surveys <- x$metadata$surveys
  times <- x$metadata$times
  reference <- x$metadata$reference
  # This allows treating fixed date trajectories as sites for plotting purposes
  if(inherits(x, "fd.trajectories")) {
    sites <- x$metadata$fdT
  } else if(inherits(x, "cycles")) {
    sites <- x$metadata$cycles
    warning("Function cyclePCoA() may be more appropriate for cycles")
  } else if(inherits(x, "sections")) {
    sites <- x$metadata$sections
  } else {
    sites <- x$metadata$sites
  }
  isref <- .isReference(reference, length(sites))
  siteIDs <- unique(sites[!isref])

  cmd_D2 <- cmdscale(d,eig=TRUE, add=TRUE, k=nrow(as.matrix(d))-1)
  
  x<-cmd_D2$points[,axes[1], drop = FALSE]
  y <- rep(0, length(x))
  if(ncol(cmd_D2$points)>1) {
    y<-cmd_D2$points[,axes[2], drop = FALSE]
  }
  plot(x,y, type="n", asp=1, xlab=paste0("PCoA ",axes[1]," (", round(100*cmd_D2$eig[axes[1]]/sum(cmd_D2$eig)),"%)"), 
       ylab=paste0("PCoA ",axes[2]," (", round(100*cmd_D2$eig[axes[2]]/sum(cmd_D2$eig)),"%)"))
  
  #Draw arrows
  for(i in seq_along(siteIDs)) {
    ind_surv <- which(sites==siteIDs[i] & !isref)
    #Surveys may not be in order
    if(!is.null(surveys)) ind_surv <- ind_surv[order(surveys[ind_surv])]
    if(length(ind_surv) < 2) next
    for(t in 1:(length(ind_surv)-1)) {
      niini <-ind_surv[t]
      nifin <-ind_surv[t+1]
      if(!is.null(traj.colors)) arrows(x[niini],y[niini],x[nifin],y[nifin], col = traj.colors[i], ...)
      else arrows(x[niini],y[niini],x[nifin],y[nifin], ...)
      if(survey.labels) {
        text(x[niini],y[niini], labels = ifelse(!is.null(surveys), surveys[niini],t), pos = 3)
        if(t==(length(ind_surv)-1)) {
          text(x[nifin],y[nifin], labels = ifelse(!is.null(surveys), surveys[nifin],t+1), pos = 3)
        }
      }
      if(time.labels) {
        text(x[niini],y[niini], labels = paste0(times[niini]), pos = 3)
        if(t==(length(ind_surv)-1)) {
          text(x[nifin],y[nifin], labels = paste0(times[nifin]), pos = 3)
        }
      }
    }
  }
  #Draw reference points
  if(any(isref)) .drawReferencePoints(x, y, reference, isref, ref.pch, ref.col, ref.cex)
  #Return cmdscale result
  invisible(cmd_D2)
}

#' @rdname trajectoryPlot
#' @param coords A data.frame or matrix where rows are ecological states and columns are coordinates in an arbitrary space
#' @param sites A vector indicating the site corresponding to each ecological state.
#' @param surveys A vector indicating the survey corresponding to each ecological state (only necessary when surveys are not in order).
#' @param times A numeric vector indicating survey times.
#' @param reference A vector of length equal to the number of rows in \code{coords}, with \code{NA} values for trajectory states and labels for reference points (see details). If \code{NULL} all rows are considered trajectory states.
#' @export
trajectoryPlot<-function(coords, sites, surveys = NULL, times = NULL, traj.colors = NULL, axes=c(1,2), 
                         survey.labels = FALSE, time.labels = FALSE, 
                         reference = NULL, ref.pch = 19, ref.col = "black", ref.cex = 1, ...) {
  if(length(sites)!=nrow(coords)) stop("'sites' needs to be of length equal to the number of rows in 'coords'")
  if(!is.null(reference)) {
    if(length(reference)!=nrow(coords)) stop("'reference' needs to be of length equal to the number of rows in 'coords'")
  }
  isref <- .isReference(reference, nrow(coords))
  if(!is.null(surveys)) {
    if(length(sites)!=length(surveys)) stop("'sites' and 'surveys' need to be of the same length")
  } else {
    surveys <- rep(NA, length(sites))
    for(s in unique(sites[!isref])) {
      sel <- (sites==s) & !isref
      surveys[sel] <- 1:sum(sel)
    }
  }
  
  siteIDs <- unique(sites[!isref])

  xp <- coords[, axes[1]]
  yp <- coords[,axes[2]]
  plot(xp,yp, type="n", asp=1, xlab=paste0("Axis ",axes[1]), 
       ylab=paste0("Axis ",axes[2]))
  
  #Draw arrows
  for(i in seq_along(siteIDs)) {
    ind_surv <- which(sites==siteIDs[i] & !isref)
    #Surveys may not be in order
    if(!is.null(surveys)) ind_surv <- ind_surv[order(surveys[ind_surv])]
    if(length(ind_surv) < 2) next
    for(t in 1:(length(ind_surv)-1)) {
      niini <-ind_surv[t]
      nifin <-ind_surv[t+1]
      if(!is.null(traj.colors)) arrows(xp[niini],yp[niini],xp[nifin],yp[nifin], col = traj.colors[i], ...)
      else arrows(xp[niini],yp[niini],xp[nifin],yp[nifin], ...)
      if(survey.labels) {
        text(xp[niini],yp[niini], labels = ifelse(!is.null(surveys), surveys[niini],t), pos = 3)
        if(t==(length(ind_surv)-1)) {
          text(xp[nifin],yp[nifin], labels = ifelse(!is.null(surveys), surveys[nifin],t+1), pos = 3)
        }
      }
      if(time.labels) {
        text(xp[niini],yp[niini], labels = paste0(ifelse(!is.null(times), times[niini],t)), pos = 3)
        if(t==(length(ind_surv)-1)) {
          text(xp[nifin],yp[nifin], labels = paste0(ifelse(!is.null(times), times[nifin],t)), pos = 3)
        }
      }
      
    }
  }
  #Draw reference points
  if(any(isref)) .drawReferencePoints(xp, yp, reference, isref, ref.pch, ref.col, ref.cex)
}

# Logical vector indicating which states are reference points (non-NA, non-empty values)
.isReference <- function(reference, n) {
  if(is.null(reference)) return(rep(FALSE, n))
  !is.na(reference) & as.character(reference) != ""
}

# Resolves a reference point style argument ('v') to one value per reference group ('groups'):
# named vectors are matched to group labels, unnamed vectors are recycled over groups
.refStyle <- function(v, groups, argname) {
  if(!is.null(names(v))) {
    if(!all(groups %in% names(v))) stop(paste0("'", argname, "' names must include all reference labels"))
    return(unname(v[groups]))
  }
  rep_len(v, length(groups))
}

# Draws reference points with their labels. Reference points sharing the same label form a group:
# they are drawn with the same style and the label is written once, at the group's mean position
.drawReferencePoints <- function(xp, yp, reference, isref, ref.pch, ref.col, ref.cex) {
  x <- xp[isref]
  y <- yp[isref]
  labs <- as.character(reference[isref])
  groups <- unique(labs)
  idx <- match(labs, groups)
  pch_g <- .refStyle(ref.pch, groups, "ref.pch")
  col_g <- .refStyle(ref.col, groups, "ref.col")
  cex_g <- .refStyle(ref.cex, groups, "ref.cex")
  points(x, y, pch = pch_g[idx], col = col_g[idx], cex = cex_g[idx])
  xg <- as.vector(tapply(x, idx, mean))
  yg <- as.vector(tapply(y, idx, mean))
  text(xg, yg, labels = groups, pos = 3, col = col_g, cex = cex_g, xpd = TRUE)
}
