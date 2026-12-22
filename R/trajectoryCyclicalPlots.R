#' Cyclical trajectory plots
#' 
#' Plotting functions to display cycles and fixed-date trajectories in Cyclical Ecological Trajectory Analysis:
#' \itemize{
#'  \item{Function \code{cyclePCoA} removes unwanted points (see details) and performs principal coordinates analysis (\code{\link{cmdscale}}) and draws cycles in the ordination scatterplot.}
#'  \item{Function \code{fixedDateTrajectoryPCoA} performs principal coordinates analysis (\code{\link{cmdscale}}) and draws fixed date trajectories in the ordination scatterplot.}
#' }
#' 
#' @encoding UTF-8
#' @name trajectoryCyclicalPlots
#' 
#' @details
#' The functions \code{cyclePCoA} and \code{fixedDateTrajectoryPCoA} give adapted graphical representation of cycles and fixed-date trajectories using principal coordinate analysis (PCoA, see \code{\link{cmdscale}}).  
#' Function \code{cyclePCoA} handles external and potential interpolated ecological states so that they are correctly taken in account in PCoA (i.e. avoiding duplication, and reducing the influence of interpolated ecological states as much as possible). In case of centered cycles, the influence of these ecological states will grow as they will not correspond to duplications anymore.
#' In case of centered cycles, the intended use is to set the parameter \code{centered} to \code{TRUE}.  
#' 
#' If cycles or fixed-date trajectories include reference points (i.e. if they were obtained using \code{drop_reference = FALSE} in \code{\link{extractCycles}} or \code{\link{extractFixedDateTrajectories}}), 
#' reference points are included in the PCoA and displayed as symbols with their labels (see also \code{\link{trajectoryPCoA}}).
#' 
#' 
#' @return 
#' Functions \code{cyclePCoA} and \code{fixedDateTrajectoryPCoA} return the results of calling of \code{\link{cmdscale}} (where reference points, if any, are the last rows of the ordination coordinates).
#' 
#' @author Nicolas Djeghri, UBO
#' @author Miquel De \enc{Cáceres}{Caceres}, CREAF
#' 
#' @references
#' Djeghri N, Sturbois A, Hélaouët P, Geissmann Q, Rimmelin-Maury P, Boyé A, Gauthier O, De Cáceres M (2026). Going round in cycles but going somewhere: Deciphering cyclical dynamics using Ecological Trajectory Analysis. Ecological Monographs 96(2), e70058.
#' 
#' @seealso \code{\link{trajectoryCyclical}}, \code{\link{cmdscale}},  \code{\link{cycleShiftArrows}}
#' 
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
#' #And extract the cycles and fixed date trajectories:
#' cyclesToy <- extractCycles(x = cyclicalTrajToy,
#'                            cycleDuration = cycleDurationToy)
#' fdTrajToy <- extractFixedDateTrajectories(x = cyclicalTrajToy,
#'                                           cycleDuration = cycleDurationToy)
#' 
#' #CETA plotting functions:
#' cyclePCoA(cyclesToy)
#' fixedDateTrajectoryPCoA(fdTrajToy)
#' 
#' #After centering of cycles, set  parameter centered to TRUE in cyclePCoA():
#' cent_cyclesToy <- centerTrajectories(cyclesToy)
#' cyclePCoA(cent_cyclesToy, centered = TRUE)
#' 
#' #Cyclical trajectory with two reference points
#' cyclicalTrajToyRef <- defineTrajectories(d = dist(rbind(matToy, c(0, 1), c(1.5, -1))),
#'                                          sites = c(sitesToy, NA, NA),
#'                                          times = c(timesToy, NA, NA),
#'                                          reference = c(rep(NA, length(timesToy)), "Ref A", "Ref B"))
#' 
#' #Reference points are displayed if they are kept when extracting cycles
#' #or fixed date trajectories:
#' cyclePCoA(extractCycles(x = cyclicalTrajToyRef,
#'                         cycleDuration = cycleDurationToy,
#'                         drop_reference = FALSE))
#' fixedDateTrajectoryPCoA(extractFixedDateTrajectories(x = cyclicalTrajToyRef,
#'                                                      cycleDuration = cycleDurationToy,
#'                                                      drop_reference = FALSE))
#' 
#' 
#' @param x The full output of function \code{\link{extractCycles}} or \code{\link{extractFixedDateTrajectories}} as appropriate, an object of class \code{\link{cycles}} or \code{\link{fd.trajectories}}.
#' @param centered Boolean. Have the cycles been centered? Default to FALSE.
#' @param sites.colors The colors applied to the different sites. The cycles will be distinguished (old to recent) by increasingly lighter tones of the provided colors.
#' @param cycles.colors The colors applied to the different cycles. Not compatible with \code{sites.colors}.
#' @param print.names A boolean flag to indicate whether the names of cycles or fixed-date trajectories should be printed.
#' @param print.init.points A boolean flag to indicate whether an initial point at the start of cycles should be printed (useful to spot the start of cycles in graphs containing many trajectories).
#' @param cex.init.points The size of initial points.
#' @param axes The pair of principal coordinates to be plotted.
#' @param ref.pch,ref.col,ref.cex Symbol, color and size (also used for labels) of reference points (if any). Values are recycled over reference labels (groups), in order of first appearance, or matched to labels if named (see \code{\link{trajectoryPlot}}).
#' @param ... Additional parameters for function \code{\link{arrows}}.
#' @export
cyclePCoA <- function (x, 
                       centered=FALSE,
                       sites.colors=NULL,
                       cycles.colors=NULL,
                       print.names=FALSE,
                       print.init.points=FALSE,
                       cex.init.points=1,
                       axes=c(1,2), 
                       ref.pch = 19, ref.col = "black", ref.cex = 1, ...)
{
  if (!inherits(x, "cycles"))
    stop ("cyclePCoA takes as main input the whole output of function extractCycles")
  #reference points (if any) are included in the PCoA but not in cycle drawing
  refs <- .referenceIndices(x)
  dfull <- as.matrix(x$d)
  x <- .dropReference(x)
  
  if ((!is.null(sites.colors)) & (!is.null(cycles.colors)))
    stop ("arguments sites.colors and cycles.colors cannot be used together")
  
  if (!is.null(sites.colors)){
    if (length(sites.colors)!=length(unique(x$metadata$sites)))
      stop ("sites.colors must have the same number of colors as the number of sites")
    names(sites.colors) <- unique(x$metadata$sites)
  }
  if (!is.null(cycles.colors)){
    if (length(cycles.colors)!=length(unique(x$metadata$cycles)))
      stop ("cycles.colors must have the same number of colors as the number of cycles")
    names(cycles.colors) <- unique(x$metadata$cycles)
  }
  
  #first isolate the subset of the data on which the PCoA must be performed
  if (centered){
    D <- as.dist(dfull[c(refs$traj, refs$ref), c(refs$traj, refs$ref)])
    PCoA <- cmdscale(D,eig=TRUE, add=TRUE, k=nrow(as.matrix(D))-1)
    
    metadataD <- x$metadata
    
  }else{
    selec <- integer(0)
    #this loop will first isolate the non-duplicated external ecological states
    #then it will add the internal ecological states (and removing possible overlap)
    for (i in unique(x$metadata$sites)){
      sitei <- x$metadata$sites==i
      timesi <- x$metadata$times[sitei]
      inti <- (x$metadata$internal)[sitei]
      
      #In there we will have the non-duplicated external ecological states
      nonDuplExt <- table(timesi[inti==FALSE])
      nonDuplExt <-as.numeric((names(nonDuplExt[nonDuplExt==1])))
      
      #Here we ensure the external ecological states do not correspond to already existing internal ecological states
      TimesExtToKeepi <- setdiff(nonDuplExt,timesi[inti])
      selec <- c(selec,which(round(x$metadata$times,9)%in%round(TimesExtToKeepi,9)
                             &
                             x$metadata$sites==i))
    }
    selec <- sort(c(selec,which(x$metadata$internal)))#and add all internal ecological states
    
    D <- as.dist(dfull[c(refs$traj[selec], refs$ref), c(refs$traj[selec], refs$ref)])
    
    PCoA <- cmdscale(D,eig=TRUE, add=TRUE, k=nrow(as.matrix(D))-1)
    
    metadataD <- x$metadata[selec,]
  }
  
  #Plotting
  xall <- PCoA$points[,axes[1]]
  yall <- PCoA$points[,axes[2]]
  ntraj <- length(xall) - length(refs$ref)
  xp <- xall[seq_len(ntraj)]
  yp <- yall[seq_len(ntraj)]
  
  plot(xall,yall, type="n", asp=1, xlab=paste0("PCoA ",axes[1]," (", round(100*PCoA$eig[axes[1]]/sum(PCoA$eig)),"%)"), 
       ylab=paste0("PCoA ",axes[2]," (", round(100*PCoA$eig[axes[2]]/sum(PCoA$eig)),"%)"))
  
  for (i in 1:length(unique(metadataD$sites))){
    sitei <- metadataD$sites==unique(metadataD$sites)[i]
    cyclesi <- unique(metadataD$cycles[sitei])
    
    #prepare colors for cycles
    if (!is.null(cycles.colors)){
      colorCycles <- cycles.colors[cyclesi]
    }else{
      if (!is.null(sites.colors)){
        colorCycles <- rep(sites.colors[i],length(cyclesi))
        colorCycles <- rgb(t(col2rgb(colorCycles)/255)+t(c(1,1,1)-col2rgb(colorCycles)/255)*seq(0,0.5,length.out=length(cyclesi)))
        names(colorCycles) <- cyclesi
      }else{
        colorCycles <- rep("black",length(cyclesi))
        colorCycles <- rgb(t(col2rgb(colorCycles)/255)+t(c(1,1,1)-col2rgb(colorCycles)/255)*seq(0,0.5,length.out=length(cyclesi)))
        names(colorCycles) <- cyclesi
      }
    }
    
    for (j in cyclesi){
      cyclejinput <- x$metadata$cycles==j
      
      timesjinput <- x$metadata$times[cyclejinput]
      
      if (centered == T){
        selec <- (metadataD$times%in%timesjinput) & sitei & (metadataD$cycles==j)
      }else{
        selec <- (metadataD$times%in%timesjinput) & sitei
      }
      
      
      timesj <- metadataD$times[selec]
      xarrows <- xp[selec][order(timesj)]
      yarrows <- yp[selec][order(timesj)]
      
      #main arrows
      arrows(x0=xarrows[1:(length(xarrows)-1)],y0=yarrows[1:(length(yarrows)-1)],
             x1=xarrows[2:length(xarrows)],y1=yarrows[2:length(yarrows)],
             col=colorCycles[j],...)
      
      #add the interpolated ecological states if any
      if (is.null(x$interpolationInfo)==FALSE){
        #addition may be made at the start and/or at the end of the cycle
        #for the start:
        if ((min(timesjinput)%in%timesj)==FALSE){
          selecInt <- x$metadata$times==min(timesjinput)&x$metadata$cycles==j
          IntCoef <- x$interpolationInfo[selecInt]
          
          timeprevious <- max(metadataD$times[(metadataD$times<min(timesjinput)) & sitei])
          EcolStatePrevious <- (metadataD$times==timeprevious) & sitei
          
          xprevious <- xp[EcolStatePrevious]
          yprevious <- yp[EcolStatePrevious]
          
          x1Int <- xarrows[1]
          y1Int <- yarrows[1]
          
          x0Int <- xprevious+(x1Int-xprevious)*IntCoef
          y0Int <- yprevious+(y1Int-yprevious)*IntCoef
          
          arrows(x0=x0Int,y0=y0Int,x1=x1Int,y1=y1Int,col=colorCycles[j],...)
        }
        #for the end:
        if ((max(timesjinput)%in%timesj)==FALSE){
          selecInt <- (x$metadata$times==max(timesjinput)) & (x$metadata$cycles==j)
          IntCoef <- x$interpolationInfo[selecInt]
          timenext <- min(metadataD$times[metadataD$times>max(timesjinput) & (metadataD$sites==unique(metadataD$sites)[i])])
          EcolStateNext <- (metadataD$times==timenext) & (metadataD$sites==unique(metadataD$sites)[i])
          
          xnext <- xp[EcolStateNext]
          ynext <- yp[EcolStateNext]
          
          x0Int <- xarrows[length(xarrows)]
          y0Int <- yarrows[length(yarrows)]
          
          x1Int <- x0Int+(xnext-x0Int)*IntCoef
          y1Int <- y0Int+(ynext-y0Int)*IntCoef
          
          segments(x0=x0Int,y0=y0Int,x1=x1Int,y1=y1Int,col=colorCycles[j],...)
        }
      }
      #potentially print cycle names and initial points
      if (print.init.points==TRUE){
        points(x=xarrows[1],y=yarrows[1],bg=colorCycles[j],pch=21,cex=cex.init.points)
      }
      if (print.names==TRUE){
        text(x=xarrows[1],y=yarrows[1],j,col=colorCycles[j])
      }
      
    }
  }
  #Draw reference points
  if (length(refs$ref)>0){
    .drawReferencePoints(xall[-seq_len(ntraj)], yall[-seq_len(ntraj)], refs$labels, 
                         rep(TRUE, length(refs$ref)), ref.pch, ref.col, ref.cex)
  }
  invisible(PCoA)
}


#' @rdname trajectoryCyclicalPlots
#' @param x The full output of function \code{\link{extractCycles}} or \code{\link{extractFixedDateTrajectories}} as appropriate, an object of class \code{\link{cycles}} or \code{\link{fd.trajectories}}.
#' @param fixedDates.colors The colors applied to the different fixed dates trajectories. Defaults to a simple RGB circular color palette.
#' @param sites.lty The line type for the different sites (see \code{\link{par}}, \code{"lty"}).
#' @param print.names A boolean flag to indicate whether the names of cycles or fixed-date trajectories should be printed.
#' @param add.cyclicalTrajectory A boolean flag to indicate whether the original cyclical trajectory should also be drawn as background.
#' @param axes The pair of principal coordinates to be plotted.
#' @param ref.pch,ref.col,ref.cex Symbol, color and size (also used for labels) of reference points (if any). Values are recycled over reference labels (groups), in order of first appearance, or matched to labels if named (see \code{\link{trajectoryPlot}}).
#' @param ... Additional parameters for function \code{\link{arrows}}.
#' @export
fixedDateTrajectoryPCoA <- function (x,
                                     fixedDates.colors=NULL,
                                     sites.lty=NULL,
                                     print.names=FALSE,
                                     add.cyclicalTrajectory=TRUE,
                                     axes=c(1,2),
                                     ref.pch = 19, ref.col = "black", ref.cex = 1, ...)
{
  if (!inherits(x, "fd.trajectories"))
    stop ("fixedDateTrajectoryPCoA takes as main input the whole output of function extractFixedDateTrajectories")
  #reference points (if any) are included in the PCoA but not in trajectory drawing
  refs <- .referenceIndices(x)
  dfull <- as.matrix(x$d)
  x <- .dropReference(x)
  
  if (!is.null(sites.lty)){
    if (length(sites.lty)!=length(unique(x$metadata$sites)))
      stop ("sites.lty must have the same number of indices as the number of sites")
    names(sites.lty) <- unique(x$metadata$sites)
  }else{
    sites.lty <- rep(1,length(unique(x$metadata$sites)))
    names(sites.lty) <- unique(x$metadata$sites)
  }
  
  D <- as.dist(dfull[c(refs$traj, refs$ref), c(refs$traj, refs$ref)])
  PCoA <- cmdscale(D,eig=TRUE, add=TRUE, k=nrow(as.matrix(D))-1)
  metadataD <- x$metadata
  
  #Plotting
  xall <- PCoA$points[,axes[1]]
  yall <- PCoA$points[,axes[2]]
  ntraj <- length(xall) - length(refs$ref)
  x <- xall[seq_len(ntraj)]
  y <- yall[seq_len(ntraj)]
  
  plot(xall,yall, type="n", asp=1, xlab=paste0("PCoA ",axes[1]," (", round(100*PCoA$eig[axes[1]]/sum(PCoA$eig)),"%)"), 
       ylab=paste0("PCoA ",axes[2]," (", round(100*PCoA$eig[axes[2]]/sum(PCoA$eig)),"%)"))
  
  #Build the color palette:
  if (is.null(fixedDates.colors)){
    fixedDates.colors <- customCircularPalette(metadataD)
  }else{
    if (length(fixedDates.colors)!=length(unique(metadataD$fdT)))
      stop ("fixedDates.colors must have the same number of indices as the number of fixed date trajectories")
    names(fixedDates.colors) <- unique(metadataD$fdT)
  }
  
  #(optional) loop to plot the original cyclical trajectory
  if (add.cyclicalTrajectory==TRUE){
    for (i in unique(metadataD$sites)){
      sitei <- metadataD$sites==i
      selec <- metadataD$sites==i
      timesi <- metadataD$times[selec]
      
      xarrows <- x[selec][order(timesi)]
      yarrows <- y[selec][order(timesi)]
      
      arrows(x0=xarrows[1:(length(xarrows)-1)],y0=yarrows[1:(length(yarrows)-1)],
             x1=xarrows[2:length(xarrows)],y1=yarrows[2:length(yarrows)],
             col="grey70",lty=sites.lty[i],length=0.1)
    }
  }
  
  for (i in unique(metadataD$sites)){
    sitei <- metadataD$sites==i
    fdTi <- unique(metadataD$fdT[sitei])
    colorsfdTi <- fixedDates.colors[fdTi]
    
    for (j in fdTi){
      selec <- metadataD$fdT==j
      timesj <- metadataD$times[selec]
      
      xarrows <- x[selec][order(timesj)]
      yarrows <- y[selec][order(timesj)]
      
      arrows(x0=xarrows[1:(length(xarrows)-1)],y0=yarrows[1:(length(yarrows)-1)],
             x1=xarrows[2:length(xarrows)],y1=yarrows[2:length(yarrows)],
             col=colorsfdTi[j],lty=sites.lty[i],...)
      
      if (print.names==TRUE){
        text(x=xarrows[1],y=yarrows[1],j,col=colorsfdTi[j])
      }
    }
  }
  #Draw reference points
  if (length(refs$ref)>0){
    .drawReferencePoints(xall[-seq_len(ntraj)], yall[-seq_len(ntraj)], refs$labels, 
                         rep(TRUE, length(refs$ref)), ref.pch, ref.col, ref.cex)
  }
  invisible(PCoA)
}

#' @rdname trajectoryCyclicalPlots
#' @param x the metadata \code{\link{data.frame}} of an object of class \code{\link{fd.trajectories}}.
#' @noRd
#' @keywords internal
customCircularPalette <- function(x)
{
  #this function builds a simple custom circular color palette for fixed date trajectories plotting
  #first retrieve cycleDuration:
  cycleDuration <- sort(unique(x$times[which(x$dates==min(x$dates))]))[2]-sort(unique(x$times[which(x$dates==min(x$dates))]))[1]
  
  #prepare the colors:
  coefs.col <- tapply(x$dates,x$fdT,min)/cycleDuration
  #reds:
  reds <- rep(0,length(coefs.col))
  reds[coefs.col<1/3] <- 1-coefs.col[coefs.col<1/3]*3
  reds[coefs.col>2/3] <- (coefs.col[coefs.col>2/3]-2/3)*3
  
  #greens:
  greens <- rep(0,length(coefs.col))
  greens[coefs.col<2/3] <- 1-(coefs.col[coefs.col<2/3]-1/3)*3
  greens[coefs.col<1/3] <- coefs.col[coefs.col<1/3]*3
  
  #blues:
  blues <- rep(0,length(coefs.col))
  blues[coefs.col>1/3] <- (coefs.col[coefs.col>1/3]-1/3)*3
  blues[coefs.col>2/3] <- 1-(coefs.col[coefs.col>2/3]-2/3)*3
  
  #build the palette
  palette <- rgb(red = reds, green = greens, blue = blues)
  names(palette) <- names(coefs.col)
  palette <- palette[unique(x$fdT)]#finish with a little re-ordering
  
  return(palette)
} 
