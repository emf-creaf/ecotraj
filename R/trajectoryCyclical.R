#' Functions for Cyclical Ecological Trajectory Analysis
#'
#' The Cyclical extension of Ecological Trajectory Analysis (CETA) aims at allowing ETA to describe ecological trajectories presenting cyclical dynamics such as seasonal or day/night cycles. We call such trajectories "cyclical".
#' CETA operates by subdividing cyclical trajectories into two types of sub-trajectories of interest: cycles and fixed-date trajectories.
#' \itemize{
#' \item{Cycles are sub-trajectories joining the ecological states belonging to the same cycle.}
#' \item{Fixed-date trajectories are sub-trajectories joining the ecological states of the same date in different cycles (e.g. in a multi-annual cyclical trajectory with seasonality, a fixed-date trajectory might join all the ecological states associated with the January months of the different years).}
#' }
#' We recommend reading the vignette on CETA prior to use it.The CETA functions provided here achieve one of two goals:
#' 1) Reformatting data to analyze either cycles or fixed-date trajectories. The reformatted data can then be fed into existing ETA functions to obtain desired metrics (although special care need to be taken with cycles, see details).
#' 2) Providing new metrics relevant to cycles complementing other ETA functions.
#' 
#' CETA functions:
#' \itemize{
#' \item{Function \code{extractCycles} reformats an object of class \code{\link{trajectories}} describing one or more cyclical trajectories into a new object of class \code{\link{trajectories}} designed for the analysis cycles.}
#' \item{Function \code{extractFixedDateTrajectories} reformats an object of class \code{\link{trajectories}} describing one or more cyclical trajectories into a new object of class \code{\link{trajectories}} designed for the analysis fixed-date trajectories.}
#' \item{Function \code{cycleConvexity} computes the "convexity" of the cycles embedded in one or more cyclical trajectories.}
#' \item{Function \code{cycleShifts} computes the cyclical shifts (i.e. advances and delays) that can be obtain from one or more cyclical trajectories.}
#' }
#' 
#' @encoding UTF-8
#' @name trajectoryCyclical
#' @aliases extractCycles extractFixedDateTrajectories cycleConvexity cycleShifts cycleMetrics cycles fd.trajectories
#' 
#' @details
#' CETA is a little more time-explicit than the rest of ETA. Hence the parameter \code{times} is needed to initiate the CETA approach (classical ETA functions can work from \code{surveys} which is only ordinal).
#' CETA also distinguishes between times and dates. Times represent linear time whereas dates represent circular time (e.g. the month of year). Dates are circular variables, coming back to zero when reaching their maximum value \code{cycleDuration} corresponding to the duration of a cycle.
#' In CETA, dates are by default assumed to be \code{times} modulo \code{cycleDuration}. This should fit many applications but if this is not the case (i.e. if there is an offset between times and dates), dates can be specified. \code{dates} however need to remain compatible with \code{times} and \code{cycleDuration} (i.e. (times modulo cycleDuration) - (dates modulo cycleDuration) needs to be a constant).
#' 
#' IMPORTANT: Cycles within CETA comprises both "internal" and "external" ecological states (see the output of function \code{extractCycles}). This distinction is a solution to what we call the "December-to-January segment problem". Taking the example of a monthly resolved multi-annual time series, a way to make cycles would be to take the set of ecological states representing months from January to December of each year. However, this omits the segment linking December of year Y to January of year Y+1. However, including this segments means having two January months in the same cycle.
#' The proposed solution in CETA (in the case of this specific example) is to set the January month of year Y+1 as "external". "external" ecological states need a specific handling for some operation in ETA, namely:
#' \itemize{
#'  \item{Centering where external ecological states must be excluded from computation but included nonetheless in the procedure. This is handled automatically by the function \code{\link{centerTrajectories}}.}
#'  \item{Trajectory internal variability, where external ecological states must be excluded. This handled directly by the \code{\link{trajectoryInternalVariation}} function.}
#'  \item{Visualization through principal coordinate analysis of the cycles. The dedicated function \code{\link{cyclePCoA}} must be preferred over \code{\link{trajectoryPCoA}}.}
#' }
#' 
#' 
#' As a general rule the outputs of \code{extractCycles} should be used as inputs in other, non-CETA function (e.g. \code{trajectoryDistances}).
#' There is three important exceptions to that rule: the functions \code{cycleConvexity}, \code{cycleShifts} and \code{cycleMetrics}. Instead, the inputs of these three functions should parallel the inputs of \code{extractCycles} in a given analysis.
#' For \code{cycleConvexity}, this is because convexity uses angles obtained from the whole cyclical trajectory, and not only the cycles. For \code{cycleShifts}, this is because cyclical shifts are not obtained with respect to a particular set of cycles. For \code{cycleMetrics}, this is because it calls \code{cycleConvexity}.
#' The function instead compute the most adapted set of cycles to obtain the metric.
#' 
#' 
#' **Additional notes on function \code{cycleShifts}:** \code{cycleShifts} can be executed in two modes:\code{"real"} and \code{"average"}.
#' In \code{"real"} mode, \code{cycleShifts} takes real cycles from the dataset as reference for the computation of cyclical shifts.
#' In \code{"average"} mode, \code{cycleShifts} takes average cycles computed for the different sites (by calls to function \code{\link{averageTrajectories}}) as reference.
#' The \code{"real"} mode has the  advantage of using only observed ecological states whereas the \code{"average"} mode is  particularly useful to build time series of cyclical shifts (see CETA vignette).
#' Note that function \code{cycleShifts} is computation intensive for large data sets, it may not execute immediately.
#' 
#' Further information and detailed examples of the use of CETA functions can be found in the associated vignette.
#' 
#' @return 
#' Function \code{extractCycles} returns the base information needed to describe cycles. Its outputs are meant to be used as input for other ETA functions. Importantly, within cycles, ecological states can be considered "internal" or "external". Some operations and metrics within ETA use all ecological states whereas others use only "internal" ones (see details). Function \code{extractCycles} returns an object of class \code{cycles} containing:
#' \itemize{
#'  \item{\code{d}: an object of class \code{\link{dist}}, the new distance matrix describing the cycles. To take in account ecological states that are both the end of a cycle and the start of another,\code{d} contains duplications. As compared to the input matrix, \code{d} may present deletions of ecological states that do not belong to any cycles (e.g. due to \code{minEcolStates}))}
#'  \item{\code{metadata}: an object of class \code{\link{data.frame}} describing the ecological states in \code{d} with columns:
#'    \itemize{
#'      \item{\code{sites}: the sites associated to  each ecological states.}
#'      \item{\code{Cycles}: the names of the cycle each ecological states belongs to. The cycle name is built by combining the site name with C1, C2, C3... in chronological order.}
#'      \item{\code{surveys}: renumbering of the surveys to describe individual Cycles.}
#'      \item{\code{times}: the times associated to each ecological states.}
#'      \item{\code{internal}: a boolean vector with \code{TRUE} indicating "internal" ecological states whereas \code{FALSE} indicates "external" ecological states. This has implications for how the outputs of \code{extractCycles} are treated by other ETA functions (see details).}
#'      \item{\code{dates}: the dates associated to each ecological states.}
#'      }
#'    }
#'  \item{\code{interpolationInfo}: an output that only appear if ecological states have been interpolated. It is used internally by plotting functions (see \code{\link{cyclePCoA}}) but is not intended to be of interest to the end user.}
#' }
#' 
#' Function \code{extractFixedDateTrajectories} returns the base information needed to describe fixed-date trajectories. Its outputs are meant to be used as inputs for other ETA functions in order to obtain desired metrics. Function \code{extractFixedDateTrajectories} returns an object of class \code{fd.trajectories} containing:
#' \itemize{
#'  \item{\code{d}: an object of class \code{\link{dist}}, the new distance matrix describing the fixed-date trajectories. As compared to the input matrix, \code{d} may present deletions of ecological states that do not belong to any fixed-date trajectories (e.g. due to \code{minEcolStates}))}
#'  \item{\code{metadata}: an object of class \code{\link{data.frame}} describing the ecological states in \code{d} with columns:
#'    \itemize{
#'      \item{\code{sites}: the sites to  each ecological states.}
#'      \item{\code{fdT}: the names of the fixed-date trajectory each ecological states belongs to. The fixed-date trajectory name is built by combining the site name with "fdT" and the name of the fixed date (from \code{namesFixedDate}).}
#'      \item{\code{surveys}: renumbering of the surveys to describe individual fixed date trajectories.}
#'      \item{\code{times}: the times associated to each ecological states.}
#'      \item{\code{dates}: the dates associated to each ecological states.}
#'      }
#'    }
#' }
#' 
#' Function \code{cycleConvexity} returns the a vector containing values between 0 and 1 describing the convexity of cycles. Importantly, outputs of \code{extractCycles} should not be used as inputs for \code{cycleConvexity} (see details).
#'
#' Function \code{cycleShifts} returns an object of class \code{\link{data.frame}} describing cyclical shifts (i.e. advances and delays). Importantly, outputs of \code{extractCycles} should not be used as inputs for \code{cycleShifts} (see details). The columns of the \code{\link{data.frame}} are:
#' \itemize{
#'      \item{\code{site}: the site for which each cycle shift has been computed.}
#'      \item{\code{dateCS}: the date for which a cycle shift has been computed.}
#'      \item{\code{timeCS}: the time of the ecological state for which a cycle shift has been computed (i.e. the time associated to the projected ecological state).}
#'      \item{\code{timeRef}: the time associated to the reference ecological state (a name if \code{mode = "average"}).}
#'      \item{\code{timeScale}: the time difference between the reference and the projected ecological state (\code{NA} if \code{mode = "average"}).}
#'      \item{\code{cyclicalShift}: the cyclical shift computed (an advance if positive, a delay if negative) in the same units as the times input.}
#' }
#' 
#' Function \code{cycleMetrics} returns a data frame where rows are cycles and columns are different cycle metrics.
#' 
#' @author Nicolas Djeghri, UBO
#' @author Miquel De \enc{Cáceres}{Caceres}, CREAF
#' 
#' @references
#' Djeghri N, Sturbois A, Hélaouët P, Geissmann Q, Rimmelin-Maury P, Boyé A, Gauthier O, De Cáceres M (2026). Going round in cycles but going somewhere: Deciphering cyclical dynamics using Ecological Trajectory Analysis. Ecological Monographs 96(2), e70058.
#' 
#' @seealso \code{\link{trajectoryCyclicalPlots}}, \code{\link{cycleShiftArrows}}, \code{\link{trajectoryMetrics}}, \code{\link{trajectoryComparison}}, \code{\link{trajectoryConvergencePlot}}
#' 
#' @examples
#' #First build a toy dataset with:
#' #The sampling times of the time series
#' timesToy <- 0:30 
#' 
#' #The duration of the cycles (i.e. the periodicity of the time series)
#' cycleDurationToy <- 10 
#' 
#' #The sites sampled (only one named "A")
#' sitesToy <- rep(c("A"),length(timesToy)) 
#' 
#' #And prepare a trend term
#' trend <- 0.05
#' 
#' #Build cyclical data (note that we apply the trend only to x):
#' x <- sin((timesToy*2*pi)/cycleDurationToy)+trend*timesToy
#' y <- cos((timesToy*2*pi)/cycleDurationToy)
#' matToy <- cbind(x,y)
#' 
#' #And express it as distances:
#' dToy <- dist(matToy)
#' 
#' #Make it an object of class trajectory:
#' cyclicalTrajToy <- defineTrajectories(d = dToy,
#'                                       sites = sitesToy,
#'                                       times = timesToy)
#' 
#' #At this stage, cycles and / or fixed date trajectories are not isolated.
#' #This done with the two CETA "extract" functions:
#' cyclesToy <- extractCycles(x = cyclicalTrajToy,
#'                            cycleDuration = cycleDurationToy)
#' fdTrajToy <- extractFixedDateTrajectories(x = cyclicalTrajToy,
#'                                           cycleDuration = cycleDurationToy)
#' 
#' #The output of these functions can be used as input
#' #for other ETA functions to get metrics of interest
#' #such as trajectory length:
#' trajectoryLengths(x = cyclesToy)
#' trajectoryLengths(x = fdTrajToy)
#' 
#' #or distances between trajectories:
#' trajectoryDistances(x = cyclesToy)
#' trajectoryDistances(x = fdTrajToy)
#' 
#' #In addition CETA adds two additional specific metrics.
#' #that require the same inputs as function extractCycles():
#' cycleConvexity(x = cyclicalTrajToy,
#'                cycleDuration = cycleDurationToy)
#' #The NA with the first cycle, is expected:
#' #Cycle convexity cannot be computed right at the boundary of the time series
#' cycleShifts(x = cyclicalTrajToy,
#'             cycleDuration = cycleDurationToy)
#' #Note that because our cycles are perfectly regular here, the cyclicalShift
#' #computed are all 0 (or close because of R's computing approximations)
#' 
#' #Subsetting cycles and fixed date trajectories:
#' subsetTrajectories(cyclesToy,
#'                    subtrajectory_selection = "A_C1") 
#' subsetTrajectories(fdTrajToy,
#'                    subtrajectory_selection = c("A_fdT_2","A_fdT_4"))
#'                 
#' #General metrics describing the geometry of cycles:
#' cycleMetrics(x = cyclicalTrajToy,
#'              cycleDuration = cycleDurationToy)
#'              
#'
#' @rdname trajectoryCyclical
#' @param x An object of class \code{\link{trajectories}} describing a cyclical trajectory.
#' @param cycleDuration A value indicating the duration of a cycle. Must be in the same units as times.
#' @param dates An optional vector indicating the dates (< \code{cycleDuration}) corresponding to each ecosystem state. Must be in the same units as times. Defaults to times modulo cycleDuration (see details).
#' @param startdate An optional value indicating at which date the cycles must begin. Must be in the same units as times. Defaults to \code{min(dates)}.
#' @param externalBoundary An optional string, either \code{"end"} or \code{"start"}, indicating whether the start or end of the cycles must be considered "external". Defaults to \code{"end"}.
#' @param minEcolStates An optional integer indicating the minimum number of ecological states to return a cycle. Cycle comprising less ecological states than minEcolStates are discarded and do not appear in the output of the function. Defaults to 3.
#' @param drop_reference A boolean flag to indicate whether reference points (see \code{reference} in \code{\link{defineTrajectories}}) should be dropped from the output of \code{extractCycles} and \code{extractFixedDateTrajectories}. If \code{FALSE}, reference points are kept at the end of the output (with missing values in all metadata columns except \code{reference}), so that they can be used in \code{\link{trajectoryReferenceComparison}}. Other functions drop reference points from their input.
#' @export
extractCycles <- function(x,
                          cycleDuration,
                          dates = NULL,
                          startdate = NA,
                          externalBoundary = "end",
                          minEcolStates = 3,
                          drop_reference = TRUE)
{
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  dates <- .dropReferenceValues(x, dates)
  # Cycles are determined without reference points
  xt <- .dropReference(x)
  if(inherits(x, "fd.trajectories")) stop("'x' should NOT be of class `fd.trajectories`")
  if(inherits(x, "cycles")) stop("'x' should NOT be of class `cycles`")
  if(inherits(x, "sections")) stop("'x' should NOT be of class `sections`")
  
  d <- xt$d
  sites <- xt$metadata$sites
  times <- xt$metadata$times
  
  if(is.null(dates)) dates <- times%%cycleDuration
  if(is.na(startdate)) startdate <- min(dates)
  
  if (nrow(as.matrix(d))!=length(sites)|length(sites)!=length(times)|length(sites)!=length(dates))
    stop("The lengths of sites, times, and dates must corespond to the dimension of d")
  
  check <- (times%%cycleDuration-(dates%%cycleDuration))%%cycleDuration
  if (any(round(check-check[1],12)!=0))
    stop("provided times and dates are not compatible given cycleDuration")
  
  #Goal of the function: reshape its inputs to give them to extractTrajectorySections
  Traj <- integer(0)
  tstart <- integer(0)
  tend <- integer(0)
  namesCycles <- integer(0)
  
  #This loops build Traj, tstart and tend that will be fed into extractTrajectorySections
  for (i in unique(sites)){
    truc <- data.frame(times[sites==i],dates[sites==i])
    colnames(truc) <- c("times","dates")
    truc <- truc[order(truc$times),]
    
    tstarti <- truc$times[1]+((startdate+cycleDuration)-truc$dates[1])%%cycleDuration
    tstarti <- seq(from=tstarti,to=max(truc$times),by=cycleDuration)
    
    tendi <- tstarti[2:length(tstarti)]
    tstarti <- tstarti[1:(length(tstarti)-1)]
    
    #take in account the minimum number of ecological states required
    if (externalBoundary=="end"){
      selec <- table(cut(truc$times,c(tstarti,tendi[length(tendi)]),right=F))>=minEcolStates
      
    }else if (externalBoundary=="start"){
      selec <- table(cut(truc$times,c(tstarti,tendi[length(tendi)])))>=minEcolStates
      
    }else{
      stop("externalBoundary string invalid, it can only be 'end' or 'start'")
    }
    
    tstarti <- tstarti[selec]
    tendi <- tendi[selec]
    
    tstart <- c(tstart,tstarti)
    tend <- c(tend,tendi)
    Traj <- c(Traj,rep(i,length(tstarti)))
    
    if (length(tstarti)>0){
      namesCycles <- c(namesCycles,paste0(i,paste0("_C",1:length(tstarti))))
    }
  }
  
  #End of the loop, we then add the vectors for the boundary conditions
  if (externalBoundary=="end"){
    BCstart <- rep("internal",length(tstart))
    BCend <- rep("external",length(tend))
  }else if (externalBoundary=="start"){
    BCstart <- rep("external",length(tstart))
    BCend <- rep("internal",length(tend))
  }
  
  #Now feed this into extractTrajectorySections
  #(reference points, if kept, are appended at the end by extractTrajectorySections)
  output <- extractTrajectorySections(if(drop_reference) xt else x,
                                      Traj,
                                      tstart,tend,BCstart,BCend,
                                      namesTS=namesCycles,
                                      drop_reference = drop_reference)
  
  #Add dates to the output
  offset <- tapply((times%%cycleDuration-dates%%cycleDuration),sites,min)#computing a potential offset between times and dates (the min function here is just to give a singular output, the values should be the same for a given site)
  
  dates <- rep(NA,nrow(output$metadata))
  
  for (i in unique(sites)){
    seli <- which(output$metadata$sites==i)
    dates[seli] <- ((output$metadata$times[seli]%%cycleDuration)-offset[i])%%cycleDuration
  }
  reference <- output$metadata$reference
  output$metadata <- data.frame(sites = output$metadata$sites,
                                cycles = output$metadata$sections,
                                surveys = output$metadata$surveys,
                                times = output$metadata$times,
                                dates = dates,
                                internal = output$metadata$internal)
  if(!is.null(reference)) output$metadata$reference <- reference
  
  class(output) <- c("cycles","trajectories", "list")
  return(output)
}

#' @rdname trajectoryCyclical
#' @param fixedDate An optional vector of dates for which fixed-date trajectories must be computed. Defaults to \code{unique(dates)}, resulting in returning all possible fixed-date trajectories.
#' @param namesFixedDate An optional vector of names associated to each \code{fixedDate}. Defaults to \code{round(fixedDate,2)}.
#' @param minEcolStates An optional integer indicating the minimum number of ecological states to return a fixed-date trajectory. Fixed-date trajectories comprising less ecological states than minEcolStates are discarded and do not appear in the output of the function. Defaults to 2.
#' @export 
extractFixedDateTrajectories <- function (x,
                                          cycleDuration, 
                                          dates = NULL,
                                          fixedDate = NULL,
                                          namesFixedDate = NULL,
                                          minEcolStates = 2,
                                          drop_reference = TRUE)
{
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  if(inherits(x, "fd.trajectories")) stop("'x' should NOT be of class `fd.trajectories`")
  if(inherits(x, "cycles")) stop("'x' should NOT be of class `cycles`")
  if(inherits(x, "sections")) stop("'x' should NOT be of class `sections`")
  dates <- .dropReferenceValues(x, dates)
  # Fixed-date trajectories are determined without reference points
  xt <- .dropReference(x)
  
  d <- xt$d
  sites <- xt$metadata$sites
  surveys <- xt$metadata$surveys
  times <- xt$metadata$times
  
  if(is.null(dates)) dates <- times%%cycleDuration
  if(is.null(fixedDate)) fixedDate <- sort(unique(dates%%cycleDuration))
  if(is.null(namesFixedDate)) namesFixedDate <- as.character(round(fixedDate,2))
  
  if (nrow(as.matrix(d))!=length(sites)|length(sites)!=length(times)|length(sites)!=length(dates))
    stop("The lengths of sites, times, and dates must corespond to the dimension of d")
  
  check <- (times%%cycleDuration-(dates%%cycleDuration))%%cycleDuration
  if (any(round(check-check[1],12)!=0))
    stop("provided times and dates are not compatible given cycleDuration")
  
  if (length(fixedDate)!=length(namesFixedDate))
    stop("fixedDate and namesFixedDate must have the same length")
  
  #build metadata to index everything
  fdT <- rep(NA,length(sites))
  metadata <- data.frame(sites,fdT,surveys, times,dates)
  for (i in unique(sites)){
    for (j in 1:length(fixedDate)){
      selec <- (sites==i)&(dates==fixedDate[j])
      if (sum(selec)>=minEcolStates){
        metadata$fdT[selec] <- paste0(i,"_fdT_",namesFixedDate[j])
      }
    }
  }
  #remove the lines not belonging to any fixed date trajectory
  selec <- is.na(metadata$fdT)==FALSE
  
  #reference points (if kept) are appended at the end
  refsel <- integer(0)
  if(!drop_reference && !is.null(x$metadata$reference)) {
    refsel <- which(!is.na(x$metadata$reference))
  }
  if(length(refsel)>0) {
    trajsel <- which(is.na(x$metadata$reference))[selec]
    d <- as.matrix(x$d)[c(trajsel, refsel), c(trajsel, refsel)]
  } else {
    d <- as.matrix(d)
    d <- d[selec,selec]
  }
  rownames(d) <- NULL
  colnames(d) <- NULL
  d <- as.dist(d)
  
  metadata <- metadata[selec,]
  
  #renumber surveys
  surveys <- rep(NA,nrow(metadata))
  for (i in unique(metadata$fdT)){
    surveys[metadata$fdT==i] <- order(order(metadata$times[metadata$fdT==i]))
  }
  metadata$surveys <- surveys
  if(length(refsel)>0) {
    nref <- length(refsel)
    metadata <- rbind(metadata,
                      data.frame(sites = rep(NA, nref), fdT = rep(NA, nref), surveys = rep(NA, nref),
                                 times = rep(NA, nref), dates = rep(NA, nref)))
    metadata$reference <- c(rep(NA, sum(selec)), x$metadata$reference[refsel])
    row.names(metadata) <- NULL
  }
  
  #build and return the output
  output <- list()
  output$d <- d
  output$metadata <- metadata
  class(output) <- c("fd.trajectories","trajectories", "list")
  return(output)
}

#' @rdname trajectoryCyclical
#' @param add Flag to indicate that constant values should be added (local transformation) to correct triplets of distance values that do not fulfill the triangle inequality.
#' @export
cycleConvexity <- function(x,
                           cycleDuration,
                           dates = NULL,
                           startdate = NA,
                           externalBoundary = "end",
                           minEcolStates = 3,
                           add = TRUE)
{
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  dates <- .dropReferenceValues(x, dates)
  x <- .dropReference(x)
  if(inherits(x, "fd.trajectories")) stop("'x' should NOT be of class `fd.trajectories`")
  if(inherits(x, "cycles")) stop("'x' should NOT be of class `cycles`")
  if(inherits(x, "sections")) stop("'x' should NOT be of class `sections`")
  
  sites <- x$metadata$sites
  siteIDs <- unique(sites)
  times <- x$metadata$times
  
  Cycles <- extractCycles(x,
                          cycleDuration=cycleDuration,
                          dates=dates,
                          startdate=startdate,
                          externalBoundary=externalBoundary,
                          minEcolStates=minEcolStates)
  Angles <- trajectoryAngles(x,add = add)
  
  Convexity <- integer(0)
  for(i in 1:length(siteIDs)){
    Anglesi <- Angles[i,]
    Anglesi <- Anglesi[1:(length(Anglesi)-3)]
    
    timesi <- times[sites==siteIDs[i]]
    timesi <- timesi[2:(length(timesi)-1)]
    
    #remove uncomputable angles (this happens when a segment length is 0)
    timesi <- timesi[is.na(Anglesi)==FALSE]
    Anglesi <- Anglesi[is.na(Anglesi)==FALSE]
    
    bidule <- data.frame(timesi,Anglesi)
    bidule <- bidule[order(bidule$timesi),]
    
    timesCyclesi <- Cycles$metadata$times[(Cycles$metadata$sites==siteIDs[i]) & Cycles$metadata$internal]
    Cyclesi <- Cycles$metadata$cycles[(Cycles$metadata$sites==siteIDs[i]) & Cycles$metadata$internal]
    anglesCyclesi <- rep(NA,length(Cyclesi))
    truc <- data.frame(Cyclesi,timesCyclesi,anglesCyclesi)
    truc <- truc[order(truc$timesCyclesi),]
    
    toreplace <- truc$timesCyclesi%in%bidule$timesi
    replacewith <- bidule$timesi%in%truc$timesCyclesi[toreplace]
    truc$anglesCyclesi[toreplace] <- bidule$Anglesi[replacewith]
    
    
    Convexity <- c(Convexity,360/tapply(truc$anglesCyclesi,truc$Cyclesi,sum))
  }
  Convexity <- Convexity[unique(Cycles$metadata$cycles)]
  return(Convexity)
}

#' @rdname trajectoryCyclical
#' @param mode Either \code{"real"} or \code{"average"}. Should real cycles or an average cycle be used as a reference? Defaults to \code{"real"}. See details.  
#' @param datesCS An optional vector indicating the dates for which a cyclical shift must be computed. Default to \code{unique(dates)} resulting in the computation of all possible cyclical shifts.
#' @param centering An optional boolean. Should the cycles be centered before computing cyclical shifts? Defaults to \code{TRUE}.
#' @param add Flag to indicate that constant values should be added (local transformation) to correct triplets of distance values that do not fulfill the triangle inequality.
#' @export
cycleShifts <- function (x,
                         cycleDuration,
                         mode = "real",
                         dates = NULL,
                         datesCS = NULL,
                         centering = TRUE,
                         minEcolStates = 3,
                         add = TRUE)
{
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  dates <- .dropReferenceValues(x, dates)
  x <- .dropReference(x)
  if(inherits(x, "fd.trajectories")) stop("'x' should NOT be of class `fd.trajectories`")
  if(inherits(x, "cycles")) stop("'x' should NOT be of class `cycles`")
  if(inherits(x, "sections")) stop("'x' should NOT be of class `sections`")
  if((mode!="real") & (mode!="average")) stop("Invalid value for parameter 'mode'")
  
  d <- x$d
  sites <- x$metadata$sites
  siteIDs <- unique(sites)
  surveys <- x$metadata$surveys
  times <- x$metadata$times
  
  if(is.null(dates)) dates <- times%%cycleDuration
  if(is.null(datesCS)) datesCS <- sort(unique(dates%%cycleDuration))
  
  Output <- integer(0)#this will contain the final output
  
  #for each date in datesCS, we compute all possible non-overlapping Cycles starting and ending cycleDuration/2 before and after the date.
  #those cycles will become the cycles for which a cyclical shift will be computed and the reference cycles
  
  for (i in datesCS){
    Cycles <- extractCycles(x,
                            dates=dates,
                            cycleDuration=cycleDuration,
                            startdate=(i-cycleDuration/2)%%cycleDuration,
                            externalBoundary="end",
                            minEcolStates)
    
    if (centering){
      Cycles <- centerTrajectories(Cycles)
    }
    
    for (j in 1:length(siteIDs)){#This loop goes through the sites (we only compare cyclical shifts from the same sites)
      if (mode=="real"){
        siteTag <- which(Cycles$metadata$sites==siteIDs[j])
        dateTag <- which(Cycles$metadata$dates==i)
        dateTag <- intersect(siteTag,dateTag)
        
        AllRefCycles <- unique(Cycles$metadata$cycles[siteTag])
        AllRefCycles <- AllRefCycles[1:(length(AllRefCycles)-1)]
        for (k in AllRefCycles){#This loop goes through all the Cycles that will be used as reference.
          CrefTag <- which(Cycles$metadata$cycles==k)
          CrefTag <- CrefTag[order(Cycles$metadata$times[CrefTag])]#this line re-orders the cycle according to its times to be sure its properly represented in trajectoryProjection below
          drefTag <- dateTag[dateTag%in%CrefTag]#a tag for the reference date
          dateTag <- dateTag[dateTag>max(CrefTag)]#This line ensures that the date (dateTag) which will be compared to the reference are posterior in time
          
          if ((length(drefTag)==1) & (length(dateTag)>0)){#a condition to test if the dates we want to compare exist (i.e. do they have associated ecological states?)
            #Note: there is no need to reorder the cycles as extractCycles always output them in chronological order for a given site
            
            #Find out onto which segment of Cref the ecological states of interest are projected
            projCS <- trajectoryProjection(d=Cycles$d,
                                           target=dateTag,
                                           trajectory=CrefTag,
                                           add=add)
            
            segmentsTag <- cbind(CrefTag[projCS$segment],CrefTag[projCS$segment+1],projCS$relativeSegmentPosition)
            
            #get the "times" of the projection of the ecological states
            timesProj <- Cycles$metadata$times[segmentsTag[,1]]+
              ((Cycles$metadata$times[segmentsTag[,2]]-Cycles$metadata$times[segmentsTag[,1]])*segmentsTag[,3])
            
            #get the Cyclical shifts:
            cyclicalShift <- timesProj-Cycles$metadata$times[drefTag]
            timeRef <- rep(Cycles$metadata$times[drefTag],length(dateTag))
            timeCS <- Cycles$metadata$times[dateTag]
            #Add some "metadata" to accompany the cyclical shifts computed
            PartialOutput <- data.frame(sites = rep(siteIDs[j],length(timeRef)),
                                        dateCS = rep(i,length(timeRef)),
                                        timeCS = timeCS,
                                        timeRef = timeRef,
                                        timeScale = timeCS - timeRef,
                                        cyclicalShift = cyclicalShift)
            Output <- rbind(Output,PartialOutput)
          }
        }
      }else if (mode=="average"){
        CyclesAV <- subsetTrajectories(Cycles,site_selection = siteIDs[j])
        
        nameAV <- paste("average site",siteIDs[j])
        CyclesAV <- averageTrajectories(CyclesAV,keep_members = TRUE,output_name = nameAV)
        
        dateTag <- which((CyclesAV$metadata$dates==i)&(CyclesAV$metadata$cycles!=nameAV))
        
        CrefTag <- which(CyclesAV$metadata$cycles==nameAV)
        CrefTag <- CrefTag[order(CyclesAV$metadata$times[CrefTag])]#this line re-orders the cycle according to its times to be sure its properly represented in trajectoryProjection below
        drefTag <- which((CyclesAV$metadata$dates==i)&(CyclesAV$metadata$cycles==nameAV))#a tag for the reference date
        
        
        #Find out onto which segment of Cref the ecological states of interest are projected
        projCS <- trajectoryProjection(d=CyclesAV$d,
                                       target=dateTag,
                                       trajectory=CrefTag,
                                       add=add)
        
        segmentsTag <- cbind(CrefTag[projCS$segment],CrefTag[projCS$segment+1],projCS$relativeSegmentPosition)
        
        #get the "times" of the projection of the ecological states
        timesProj <- CyclesAV$metadata$times[segmentsTag[,1]]+
          ((CyclesAV$metadata$times[segmentsTag[,2]]-CyclesAV$metadata$times[segmentsTag[,1]])*segmentsTag[,3])
        
        #get the Cyclical shifts:
        cyclicalShift <- timesProj-CyclesAV$metadata$times[drefTag]
        timeRef <- rep(nameAV,length(dateTag))
        timeCS <- CyclesAV$metadata$times[dateTag]
        #Add some "metadata" to accompany the cyclical shifts computed
        PartialOutput <- data.frame(sites = rep(siteIDs[j],length(timeRef)),
                                    dateCS = rep(i,length(timeRef)),
                                    timeCS = timeCS,
                                    timeRef = timeRef,
                                    timeScale = NA,
                                    cyclicalShift = cyclicalShift)
        Output <- rbind(Output,PartialOutput)
      }
    }
  }
  return(Output)
}

#' @rdname trajectoryCyclical
#' @export
cycleMetrics <- function(x,
                         cycleDuration,
                         dates = NULL,
                         startdate = NA,
                         externalBoundary = "end",
                         minEcolStates = 3,
                         add = TRUE)
{
  if(!inherits(x, "trajectories")) stop("'x' should be of class `trajectories`")
  dates <- .dropReferenceValues(x, dates)
  x <- .dropReference(x)
  if(inherits(x, "fd.trajectories")) stop("'x' should NOT be of class `fd.trajectories`")
  if(inherits(x, "cycles")) stop("'x' should NOT be of class `cycles`")
  if(inherits(x, "sections")) stop("'x' should NOT be of class `sections`")
  
  cycles <- extractCycles(x,
                          cycleDuration,
                          dates,
                          startdate,
                          externalBoundary,
                          minEcolStates)
  
  sites <- cycles$metadata$cycles
  internal <- cycles$metadata$internal
  
  siteIDs <- unique(sites)
  df <-  data.frame(cycle = siteIDs, site = NA,
                    n = NA, t_start = NA, t_end = NA, 
                    length = NA, mean_speed = NA, mean_angle = NA,
                    convexity = NA, internal_ss = NA, internal_variance = NA)
  for (i in 1:length(siteIDs)){
    df$site[i] <-unique(cycles$metadata$sites[sites==siteIDs[i]])
    df$n[i] <- sum(sites==siteIDs[i]&internal)
  }
  df$t_start <- tapply(cycles$metadata$times,sites,min)[siteIDs]
  df$t_end <- tapply(cycles$metadata$times,sites,max)[siteIDs]
  df$length <- trajectoryLengths(cycles)$Path
  df$mean_speed <- trajectorySpeeds(cycles)$Path
  df$convexity <- cycleConvexity(x,
                                 cycleDuration,
                                 dates,
                                 startdate,
                                 externalBoundary,
                                 minEcolStates)
  df$mean_angle <- (df$convexity*360)/df$n
  var <- trajectoryInternalVariation(cycles)
  df$internal_ss <- var[,"internal_ss"]
  df$internal_variance <- var[,"internal_variance"]
  return(df)
}
