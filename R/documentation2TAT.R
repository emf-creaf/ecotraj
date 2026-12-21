#' Shorebirds datasets
#'
#' 
#' \itemize{
#'    \item{The raw telemetry dataset (\code{redtraj_LimMoez}) was collected as part of the Migratlane research project by the Museum national d'histoire naturelle, the Liens lab / Université de la Rochelle et the Ligue pour la protection des oiseaux. The data frame is composed of 13 individuals from three shorebird species captured in the Réserve naturelle nationale de Moëze Oléron and tagged with Ornithela tracking GPS in legloop: Turnstones Arenaria interpres (n = 5, OT-3, 3 g), Red knots Calidris canutus ssp. canutus(n = 4, OT-3, 3 g), Whimbrels Numenius phaeopus (n = 4, OT-10, 10 g). We extracted data from a position recording of these birds during ten consecutive tidal cycles from the 8th to the 13th may 2024. Raw GPS locations were resampled using spatial rediscretization to account for missing fixes and standardise the tracks between individuals.}
#'    \item{Dissimilarity matrix between all pairs of tidal trajectories experienced by shorebirds (\code{Ds_LimMoez}). The dissimilarity matrix was computed by A.Sturbois from the object of class trajectory derived from the \code{redtraj_LimMoez} data set, using the \code{\link{trajectoryDistances}} function from ecotraj and the DSPD distance.}
#'    \item{Shorebirds movement metrics (\code{Traj_metrics_LimMoez}). The data frame was computed by A.Sturbois from the \code{redtraj_LimMoez} raw telemetry data set using the x and y variables at the scale of each tide event for each individual. Movement metrics were computed using ecotraj package functions, and the indices proposed by Cucherousset et Villéger to quantify isotopic diversity and calculated here with spatial variables (i.e. x and y).}
#' }
#' 
#' @encoding UTF-8
#' @format 
#' \itemize{
#'   \item{\code{redtraj_LimMoez} is an object of class data frame composed 9607 observations of 13 variables:
#'      \describe{
#'        \item{species}{Species identity}
#'        \item{ID}{Combination of the species and the individual number}
#'        \item{x}{Longitude}
#'        \item{y}{Latittude} 
#'        \item{UTC_datetime}{Full UTC date}
#'        \item{Year}{Year}
#'        \item{Month}{Month}
#'        \item{day}{day}
#'        \item{Tide_cat}{Period of the tide cycle: High, Ebbing, Low, Rising}
#'        \item{time_tide}{Order of the bird location along the tide cycle with 1 for the High tide}
#'        \item{num_tide}{Number of the tide among the ten tides. Each tide event starts at high tide and ends the location just before the location corresponding to the next high tide.}
#'     }}
#'  \item{\code{Ds_LimMoez} is an object of class dist containing 8,385 pairwise trajectory dissimilarity values}.
#'  \item{\code{Traj_metrics_LimMoez} is an object of class data frame composed 130 observations of 10 variables:
#'    \describe{
#'      \item{ID}{The ID variable that combines species and the number of the individual (e.g. Whim15 corresponds to the individual 15 of the Whimbrel species)}
#'      \item{Time}{Number of the tide, ranging from 1 to 10}
#'      \item{TP}{Trajectory path defined as the the total distance traveled over a given period.Reflects the extent of movement}
#'      \item{NC}{Net change defined as the the overall displacement of an individual over the study or period of interest}
#'      \item{NCR}{Net change ratio defined as a proxu of the movement efficiency (high = directional movement and low = localised movement (e.g.,foraging))}
#'      \item{S_Rich}{Spatial richness defined as the total area used by an organism}
#'      \item{S_Div}{Spatial divergence indicating whether locations are concentrated near the centre (low) or near edges high)}
#'      \item{S_Disp}{Spatial dispersion measuring the overall spatial dispersion. Reflects the variability in spatial use}
#'      \item{S_Eve}{Spatial eveness evaluating the regularity of the spatial distribution: 1 = evenly distributed; 0 = clustered}
#'      \item{S_Uni}{Spatial Uniqueness measuring location isolation: 0=redudant, 1=isolated}
#'     }
#'   }
#' }
#'
#' @name shorebirds
#' @aliases Ds_LimMoez redtraj_LimMoez Traj_metrics_LimMoez
#' @docType data
#' @author Rousseau P., Jomat L., Rey F., Coulomb Y., Deschamps J., Delacroix R., de Grissac S., Sturbois A., Jiguet F., Bocher P. 
#' @keywords data
#' @references 
#' 
#' https://migratlane-telemetrie.fr/ 
#' 
#' Sturbois, A., De Cáceres, M., Coulomb, Y., Deschamps, J., Delacroix, R., de Grissac, S., Donnez, M., Fournier-Sowinski, J., Joyeux, E., Jiguet, F., Jomat, L., Nardou, N., Rey, F., Rousseau, P., Bijleveld, A. I., & Bocher, P. (2026). 
#' Advancing animal movement analysis through a Two-Level Trajectory Analysis of Telemetry data (2TAT) framework. Movement Ecology. https://doi.org/10.1186/s40462-026-00736-9
NULL


#' Brent Geese movement metrics metrics
#' 
#' This data sets was computed by A.Sturbois from the raw telemetry data from 8 individual of Brent goose (Branta bernicla) accross 95 tides events in three sites along the french English channel and Atlantic coastline
#' Movement metrics were calculated using the longitude and latitudes variables at the scale of each tide event for each individual. Birds were caught and tagged as part of the Migratlane research programme by
#' Rousseau P., Jomat L., Rey F., Coulomb Y., Deschamps J., Delacroix R., de Grissac S., Sturbois A., Jiguet F., Bocher P. 
#' Movement metrics were computed using 'ecotraj' functions, and the indices proposed by Cucherousset et Villéger to quantify isotopic diversity and calculated here with spatial variables (i.e. x and y).
#' 
#'
#' @encoding UTF-8
#' @format An object of class data frame composed of 760 observations of 11 variables:
#' \describe{
#'  \item{ID}{Variable indicating the number of the individual and ranging from 1 to 8}
#'  \item{Time}{Number of the tide, ranging from 1 to 95}
#'  \item{Sites}{Three study sites: StBrieuc_bay, Morlaix_bay, Antioche_bay}
#'  \item{TP}{Trajectory path defined as the the total distance traveled over a given period.Reflects the extent of movement}
#'  \item{NC}{Net change defined as the the overall displacement of an individual over the study or period of interest}
#'  \item{NCR}{Net change ratio defined as a proxy of the movement efficiency (high = directional movement and low = localised movement (e.g.,foraging))}
#'  \item{S_Rich}{Spatial richness defined as the total area used by an organism}
#'  \item{S_Div}{Spatial divergence indicating whether locations are concentrated near the centre (low) or near edges high)}
#'  \item{S_Disp}{Spatial dispersion measuring the overall spatial dispersion. Reflects the variability in spatial use}
#'  \item{S_Eve}{Spatial evenness evaluating the regularity of the spatial distribution: 1 = evenly distributed; 0 = clustered}
#'  \item{S_Uni}{Spatial Uniqueness measuring location isolation: 0=redudant, 1=isolated}
#' }
#'
#' @name brentgeese
#' @aliases Traj_GF_metrics_ALL_BC 
#' @docType data
#' @author A. Sturbois
#' @keywords data
#' @references 
#' Sturbois, A., De Cáceres, M., Coulomb, Y., Deschamps, J., Delacroix, R., de Grissac, S., Donnez, M., Fournier-Sowinski, J., Joyeux, E., Jiguet, F., Jomat, L., Nardou, N., Rey, F., Rousseau, P., Bijleveld, A. I., & Bocher, P. (2026). 
#' Advancing animal movement analysis through a Two-Level Trajectory Analysis of Telemetry data (2TAT) framework. Movement Ecology. https://doi.org/10.1186/s40462-026-00736-9
NULL
