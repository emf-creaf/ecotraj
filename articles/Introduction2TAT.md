# Two-Level Trajectory Analysis of Telemetry Data (2TAT)

## 1. About this vignette

How can we move beyond describing *where* animals travel and start
understanding *how* they use space?

Telemetry data provide detailed information on animal locations through
time. Yet, movement patterns can be difficult to summarize when several
individuals, species or time periods are considered together. The
**Two-Level Trajectory Analysis of Telemetry data (2TAT)** framework
addresses this challenge by combining two complementary perspectives:

1.  **Geographical space**, where animal are and how spatial
    sub-trajectories can capture their spatial use strategies.
2.  **Movement-metric space**, how the animal uses the space
    independently of its specific spatial location. Each sub-trajectory
    is described using movement metrics, and the temporal sequence of
    these metrics is analysed as a multivariate trajectory.

Together, these two levels provide a way to investigate both the areas
used by animals and the way they move through, and make use of, those
areas.

This vignette follows the two applications presented in Sturbois et
al. (2026). The first focuses on three shorebird species using Antioche
Bay over repeated tidal cycles. The second compares the wintering-area
use of Brent geese along the French coast.

**What you will learn**

This vignette describe how to:

- define trajectories from telemetry locations;
- calculate trajectory path lengths and net changes;
- compare trajectories using dissimilarity matrices and hierarchical
  clustering;
- explore movement-metric trajectories using principal component
  analysis (PCA);
- visualize individual trajectories and compare movement patterns
  between individuals, species or sites.

## 2. Before you start, load the required packages

First of all, we load required libraries, including `ecotraj`:

``` r

library(ecotraj)
```

    ## Loading required package: Rcpp

``` r

library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r

library(tidyr)
library(ggplot2)
library(viridis)
```

    ## Loading required package: viridisLite

``` r

library(sf)
```

    ## Linking to GEOS 3.14.1, GDAL 3.12.2, PROJ 9.7.1; sf_use_s2() is TRUE

``` r

library(FactoMineR)
library(factoextra)
```

    ## Welcome to factoextra!

    ## Want to learn more? See two factoextra-related books at https://www.datanovia.com/library/principal-component-methods

``` r

library(corrplot)
```

    ## corrplot 0.95 loaded

``` r

library(reshape2)
```

    ## 
    ## Attaching package: 'reshape2'

    ## The following object is masked from 'package:tidyr':
    ## 
    ##     smiths

``` r

library(patchwork)
```

## 3. Application 1 — Spatio-temporal tidal use of the antioche bay by three shorebirds species

### 3.1 Study overview

We first investigate the spatio-temporal use of Antioche Bay (France) by
13 individuals belonging to three shorebird species: Whimbrel, Red Knot
and Turnstone. Each individual was monitored over ten comparable tidal
cycles as part of the Migratlane research program.

The aim is to describe the geographical trajectories followed during
these cycles, identify groups of similar trajectories, and then explore
the corresponding spatial strategies in a multivariate space of movement
metrics.

### 3.2 Loading data sets

-Resampled raw telemetry data (13 shorebird individuals / 3 species / 10
tides events) for calculation of trajectory metrics and geographical
analysis

``` r

data("redtraj_LimMoez")
head(redtraj_LimMoez, 8)
```

    ##    species     ID        x       y       date       dist        UTC_datetime
    ## 1 Whimbrel Whim15 382269.4 6539928 1715139148  14.041950 2024-05-08 05:36:28
    ## 2 Whimbrel Whim15 382271.5 6539914 1715139748  57.607984 2024-05-08 05:46:28
    ## 3 Whimbrel Whim15 382329.0 6539918 1715140348  30.762551 2024-05-08 05:56:28
    ## 4 Whimbrel Whim15 382317.6 6539890 1715140948  34.562206 2024-05-08 06:06:28
    ## 5 Whimbrel Whim15 382338.2 6539918 1715141548  18.981143 2024-05-08 06:16:28
    ## 6 Whimbrel Whim15 382357.0 6539915 1715142148  20.211907 2024-05-08 06:26:28
    ## 7 Whimbrel Whim15 382360.6 6539935 1715142748 131.305191 2024-05-08 06:36:28
    ## 8 Whimbrel Whim15 382272.7 6540032 1715143348   4.146624 2024-05-08 06:46:28
    ##   Year Month day Tide_cat time_tide num_tide
    ## 1 2024   mai   8     High         1        1
    ## 2 2024   mai   8   Ebbing         2        1
    ## 3 2024   mai   8   Ebbing         3        1
    ## 4 2024   mai   8   Ebbing         4        1
    ## 5 2024   mai   8   Ebbing         5        1
    ## 6 2024   mai   8   Ebbing         6        1
    ## 7 2024   mai   8   Ebbing         7        1
    ## 8 2024   mai   8   Ebbing         8        1

-Pre-computed dissimilarity matrix between the 130 shorebird
sub-trajectories (Note that the code to compute it is available in the
document but it is quite long to run locally).

``` r

data("Ds_LimMoez")
```

-Spatial layer used as the geographical background

``` r

st_read("TCH.shp")
```

    ## Reading layer `TCH' from data source 
    ##   `/home/miquel/Rpackages/ecotraj/vignettes/TCH.shp' using driver `ESRI Shapefile'
    ## Simple feature collection with 23823 features and 6 fields
    ## Geometry type: LINESTRING
    ## Dimension:     XY
    ## Bounding box:  xmin: 98282 ymin: 6046530 xmax: 1242421 ymax: 7110480
    ## Projected CRS: RGF93 Lambert 93

-Movement metrics data

``` r

data("Traj_metrics_LimMoez")
head(Traj_metrics_LimMoez, 8)
```

    ##       ID Time        TP        NC        NCR    S_Rich    S_Div    S_Disp
    ## 1 Whim15    1  7463.316  89.70096 0.01201892  898456.5 0.849370 0.7152350
    ## 2 Whim15    2  8502.292 104.96436 0.01234542 2556554.5 0.813786 0.5574558
    ## 3 Whim15    3  5981.034 115.43118 0.01929954  503463.0 0.902769 0.7793736
    ## 4 Whim15    4  8346.033  97.88382 0.01172819 1824157.8 0.798778 0.5324025
    ## 5 Whim15    5  6647.157 204.20312 0.03072037  689790.8 0.900880 0.6880322
    ## 6 Whim15    6  7658.098  94.86830 0.01238797 1361938.8 0.742016 0.7174647
    ## 7 Whim15    7  6102.222 363.21201 0.05952127  767251.6 0.796393 0.7597301
    ## 8 Whim15    8 11110.652 395.71037 0.03561541 3871623.2 0.889263 0.5788527
    ##      S_Eve      S_Uni
    ## 1 0.334009 0.03785643
    ## 2 0.265752 0.07438490
    ## 3 0.309203 0.06918139
    ## 4 0.292436 0.05422512
    ## 5 0.321196 0.16134452
    ## 6 0.235743 0.02332470
    ## 7 0.308673 0.07710590
    ## 8 0.250508 0.03914391

### 3.3 Defining geographical trajectories

We begin with the raw telemetry data. The distance matrix is calculated
from the two projected spatial coordinates. The
[`defineTrajectories()`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
function then organises locations into trajectories using the
tidal-cycle identifier and the temporal position of each location.

Here, `num_tide` identifies the tidal cycle and `time_tide` describes
the temporal position of each location within the cycle. Make sure that
the coordinate system and distance units are appropriate for your study
area: Euclidean distances calculated from longitude and latitude
expressed in degrees are not suitable here for measuring distances in
meters.

``` r

#defining trajectories and trajectory metrics calculations
d<-dist(redtraj_LimMoez[,c("x","y")])

x <- defineTrajectories(d, redtraj_LimMoez$num_tide, redtraj_LimMoez$time_tide)
```

### 3.4 Calculating some trajectory metrics

Two basic metrics provide complementary information about each
trajectory:

- **Trajectory path length** is the cumulative distance travelled along
  the tidal sub-trajectory. It describes the total extent of movement.
- **Net change** is the distance between the initial position and each
  subsequent position. It describes how far the animal has moved away
  from its starting point.

The ratio between the final net change and the total path length can
also be used to describe how direct a trajectory is. Values closer to
one indicate a more direct trajectory, whereas lower values indicate a
more tortuous path.

``` r

#Segment_length
SL_W_LimMoez<-trajectoryLengths(x,relativeToInitial=FALSE)
#Net_change
NC_W_LimMoez<-trajectoryLengths(x,relativeToInitial=TRUE)

SL_W_LimMoez$ID<-c(rep("Whim15",10),rep("Whim17",10),rep("Whim18",10),rep("Whim19",10),
                   rep("Knot8",10),rep("Knot12",10),rep("Knot18",10),rep("Knot22",10),
                   rep("Tunrst5",10),rep("Tunrst7",10),rep("Tunrst8",10),rep("Tunrst9",10),rep("Tunrst18",10))
SL_W_LimMoez$Time<-c(rep(1:10,13))
SL_W_LimMoez$Variable<-"Trajectory_Path"

NC_W_LimMoez$ID<-c(rep("Whim15",10),rep("Whim17",10),rep("Whim18",10),rep("Whim19",10),
                   rep("Knot8",10),rep("Knot12",10),rep("Knot18",10),rep("Knot22",10),
                   rep("Tunrst5",10),rep("Tunrst7",10),rep("Tunrst8",10),rep("Tunrst9",10),rep("Tunrst18",10))
NC_W_LimMoez$Time<-c(rep(1:10,13))
NC_W_LimMoez$Variable<-"Net_change"

# Extraction of the last non-NA value
NC_last_value <- c(apply(NC_W_LimMoez[,0:76], 1, function(x) {
  last_non_na <- tail(x[!is.na(x)], 1)
  return(last_non_na)
}))

NC_W_LimMoez$NC_last_value<-NC_last_value

NCR_L_LimMoez<-NC_W_LimMoez[,c(78,79)]
NCR_L_LimMoez$Value<-NC_W_LimMoez$NC_last_value / SL_W_LimMoez$Path
NCR_L_LimMoez$Variable<-"Net_change_ratio"
NCR_L_LimMoez<-NCR_L_LimMoez[,c(3,1,2,4)]

TP_L_LimMoez<-SL_W_LimMoez[,77:80]
colnames(TP_L_LimMoez)<- c("Value", "ID", "Time", "Variable")

NC_L_LimMoez<-NC_W_LimMoez[,c(81,78:80)]
colnames(NC_L_LimMoez)<- c("Value", "ID", "Time", "Variable")
```

The path and net-change values are calculated for each trajectory. In
the original study, these metrics are associated with individual
identity and tidal-cycle information to support subsequent comparisons.
Keep a metadata table in the same trajectory order when attaching
individual and species identifiers to the metric outputs.

### 3.5 Comparing trajectories using trajectories dissimilarity

The next step is to compare the shape and structure of the geographical
trajectories. We use here a pre-computed trajectory dissimilarity matrix
(`Ds_LimMoez`) to avoid the computation duration. This matrix contains
pairwise dissimilarity values between the 130 sub-trajectories and could
be obtain with the code
`Ds_LimMoez<-trajectoryDistances(x,distance.type = "DSPD")`, with x the
trajectory object created in section 3.3.

We use hierarchical clustering with Ward’s minimum-variance criterion.
The resulting dendrogram provides a visual summary of trajectory
resemblance.

``` r

hsxy <- hclust(Ds_LimMoez, "ward.D2")
Hst=4000 # Cutting height

groups <- cutree(hsxy, h=Hst)

vec_col<-c(ifelse(hsxy$order < 41,"#440154FF",
                  ifelse(hsxy$order < 81 & hsxy$order > 40,"#7AD151FF",
                         ifelse(hsxy$order > 80 ,"#FDE725FF","ERROR"))))

fviz_dend(
  hsxy,
  cex = 0.5,
  k = 9,
  label_cols = vec_col,
  rect = TRUE
) +
  scale_y_continuous(
    trans = scales::pseudo_log_trans(base = 10),
    breaks = c(0, 10, 100, 1000, 10000, 100000)
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 8, angle = 90, hjust = 1)
  )
```

    ## Registered S3 method overwritten by 'dendextend':
    ##   method     from 
    ##   rev.hclust vegan

![](Introduction2TAT_files/figure-html/unnamed-chunk-3-1.png)

The nine trajectory clusters identified by the hierarchical
classification pointed an individual and species segregation in the
space use of the bay. Interestingly, some clusters were characterised by
a single species while others were multi-specific, indicating that
individual spatial use of the bay was not only driven by species
membership.

The cutting height controls how many clusters are retained. It should be
selected according to the structure of the dendrogram and the ecological
question being addressed; the value used here reproduces the choice in
the original analysis.

### 3.6 Exploring the dissimilarity structure with heatmaps

Heatmaps offer another way to explore trajectory resemblance. Each cell
represents the dissimilarity between a pair of trajectories. Low values
indicate more similar trajectories, while high values indicate more
dissimilar ones.

We first display the complete matrix, then focus on within-species
comparisons. The lower triangle is removed to avoid displaying the same
pairwise comparison twice.

``` r

#Heatmap displaying trajectory dissimilarity values for all species
redtraj_LimMoez<-redtraj_LimMoez[order(redtraj_LimMoez$time_tide),]

redtraj_LimMoez$ID_tide_ind<-paste(redtraj_LimMoez$ID,"_",redtraj_LimMoez$num_tide)

ID_cluster<-as.data.frame(cbind(redtraj_LimMoez$ID_tide_ind[1:130],groups))
colnames(ID_cluster)<-c("ID_tide_ind","cluster")

redtraj_LimMoez<-merge(redtraj_LimMoez,ID_cluster,by="ID_tide_ind")

redtraj_LimMoez<-redtraj_LimMoez[order(redtraj_LimMoez$time_tide,redtraj_LimMoez$num_tide),]


DS_melt <- melt(as.matrix(Ds_LimMoez),rnames = c("row", "col"))

lower_tri<-melt(lower.tri(as.matrix(Ds_LimMoez)),rnames = c("row", "col"))

DS_melt$lower_tri<-lower_tri$value
DS_melt$Var1<-c(rep(1:130, 130))
DS_melt$Var2<-sort(c(rep(1:130, 130)))

DS_melt$sp1<-rep(redtraj_LimMoez$species[1:130],130)
DS_melt$sp2<-c(rep(redtraj_LimMoez$species[1:40],130),rep(redtraj_LimMoez$species[41:80],130),
               rep(redtraj_LimMoez$species[81:130],130))

DS_melt$ID1<-rep(redtraj_LimMoez$ID[1:130],130)
DS_melt$ID2<-c(rep(redtraj_LimMoez$ID[1:40],130),rep(redtraj_LimMoez$ID[41:80],130),
               rep(redtraj_LimMoez$ID[81:130],130))

ggplot(DS_melt[DS_melt$lower_tri %in% "FALSE",], aes(x=Var2, y=Var1, fill=value)) + 
  geom_tile() + 
  scale_fill_viridis_c()+
  theme_minimal(base_size = 14)+
  theme(axis.text.x=element_text(angle = 90, hjust = 0))+
  scale_x_continuous(name="N° Tide", limits=c(0,130), breaks=c(0,40,80,130))+
  ylab("N°Tide")+
  xlab("N°Tide")+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 12), 
        legend.text = element_text(size=12))
```

    ## Warning: Removed 130 rows containing missing values or values outside the scale range
    ## (`geom_tile()`).

![](Introduction2TAT_files/figure-html/unnamed-chunk-4-1.png)

The similarity matrix derived from the geographical space pointed that
some individuals showed more similar trajectory patterns while others
were characterised by different tidal trajectories

To produce species-specific heatmaps, a trajectory-to-species metadata
table must be available in the same order as the rows and columns of
`Ds`. The following template illustrates the filtering step once this
correspondence has been checked.

Looking at pairwise similarity values of each species within the
similarity matrix, a gradient of species variability in the space use of
the bay was observed. Higher similarity values were observed among
Turnstones compared to Whimbrels and above all Red knots, which were
characterised by an important inter-individual variability.

Heatmap displaying trajectory dissimilarity values for knots:

``` r

DS_melt_knot<-DS_melt[DS_melt$sp1 == "Redknot" & DS_melt$sp2 == "Redknot",]

ggplot(DS_melt_knot[DS_melt_knot$lower_tri %in% "FALSE",], aes(x=Var2, y=Var1, fill=value)) + 
  geom_raster() + 
  scale_fill_viridis_c(limits=c(0, 18000))+
  theme_minimal(base_size = 14)+
  theme(axis.text.x=element_text(angle = 90, hjust = 0))+
  ylab("N°Tide")+
  xlab("N°Tide")+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 12), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-5-1.png)

Heatmap displaying trajectory dissimilarity values for Whimbrels:

``` r

DS_melt_whimbrel<-DS_melt[DS_melt$sp1 == "Whimbrel" & DS_melt$sp2 == "Whimbrel",]

ggplot(DS_melt_whimbrel[DS_melt_whimbrel$lower_tri %in% "FALSE",], aes(x=Var2, y=Var1, fill=value)) + 
  geom_raster() + 
  scale_fill_viridis_c(limits=c(0, 18000))+
  theme_minimal(base_size = 14)+
  theme(axis.text.x=element_text(angle = 90, hjust = 0))+
  ylab("N°Tide")+
  xlab("N°Tide")+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 12), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-6-1.png) Heatmap
displaying trajectory dissimilarity values for turnstone:

``` r

DS_melt_turnstone<-DS_melt[DS_melt$sp1 == "Turnstone" & DS_melt$sp2 == "Turnstone",]

ggplot(DS_melt_turnstone[DS_melt_turnstone$lower_tri %in% "FALSE",], aes(x=Var2, y=Var1, fill=value)) + 
  geom_raster() + 
  scale_fill_viridis_c(limits=c(0, 18000))+
  theme_minimal(base_size = 14)+
  theme(axis.text.x=element_text(angle = 90, hjust = 0))+
  ylab("N°Tide")+
  xlab("N°Tide")+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 12), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-7-1.png)

### 3.7 Mapping geographical trajectories

Maps help connect the numerical results back to the landscape in which
movements take place. We overlay the telemetry locations and trajectory
paths on the spatial layer of Antioche Bay.

``` r

#Mapping trajectories
#Shape file data set
Oler_Moez<-st_read("TCH.shp")
```

    ## Reading layer `TCH' from data source 
    ##   `/home/miquel/Rpackages/ecotraj/vignettes/TCH.shp' using driver `ESRI Shapefile'
    ## Simple feature collection with 23823 features and 6 fields
    ## Geometry type: LINESTRING
    ## Dimension:     XY
    ## Bounding box:  xmin: 98282 ymin: 6046530 xmax: 1242421 ymax: 7110480
    ## Projected CRS: RGF93 Lambert 93

``` r

st_as_sf(Oler_Moez)
```

    ## Simple feature collection with 23823 features and 6 fields
    ## Geometry type: LINESTRING
    ## Dimension:     XY
    ## Bounding box:  xmin: 98282 ymin: 6046530 xmax: 1242421 ymax: 7110480
    ## Projected CRS: RGF93 Lambert 93
    ## First 10 features:
    ##    NumDep Annee     NUM     Source       COMM Date_PVA
    ## 1      29  2000 inconnu  TDCBDTOPO sans objet     <NA>
    ## 2      20  2002 inconnu  TDCBDTOPO sans objet     <NA>
    ## 3      59  2004 inconnu  TDCBDTOPO sans objet     <NA>
    ## 4      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 5      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 6      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 7      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 8      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 9      20  <NA> inconnu TDCBDORTHO sans objet     2007
    ## 10     20  <NA> inconnu TDCBDORTHO sans objet     2007
    ##                          geometry
    ## 1  LINESTRING (98295.2 6847238...
    ## 2  LINESTRING (1225244 6046587...
    ## 3  LINESTRING (665675.2 710936...
    ## 4  LINESTRING (1242411 6138038...
    ## 5  LINESTRING (1183664 6068851...
    ## 6  LINESTRING (1187693 6067425...
    ## 7  LINESTRING (1182538 6071873...
    ## 8  LINESTRING (1184378 6069866...
    ## 9  LINESTRING (1183468 6069192...
    ## 10 LINESTRING (1188424 6067173...

``` r

#Map and figures computations
ggplot(Oler_Moez)+
  geom_sf()+
  coord_sf(xlim = c(360500, 398000), ylim = c(6530100, 6569900), expand = FALSE)+
  geom_point(data=redtraj_LimMoez,aes(x=x,y=y,color=cluster), alpha=0.05)+
  geom_path(data=redtraj_LimMoez,aes(x=x,y=y,group=num_tide,color=cluster), alpha=0.5,
            arrow = arrow(length = unit(0.10, "cm")))+
  #scale_color_viridis(discrete = TRUE, option = "D")+
  facet_wrap(~ID, ncol=5)+
  theme_minimal(base_size = 13)+
  theme(strip.text = element_text(size = 13), 
        legend.text = element_text(size=12))+
  ylab("")+
  xlab("")
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-8-1.png)

The map above displays the raw geographical paths. To colour
trajectories according to their cluster membership, join the cluster
assignments to a trajectory metadata table first.

Spatially, cluster 1 was characterised by small trajectories in the
south east of the study area withroosting sites in the nature reserve
(Fig. 3). Turnstone 8 and Whimbrels 15 and 19 only belonged to this
trajectory cluster that also included six other individuals that were
however not exclusive to this cluster (Turnstones 5, 7 and9, Red Knots
18 and 22, Whimbrels 17 and 18). In a close area, the analysis was
interestingly able to differentiate three other trajectory clusters (4,
8, and 9) depending on the amplitude and the locations of trajectories.
These clusters characterised tidal trajectories of some Red knots and
Turnstones. Clusters 2, 3, 4, 5 tended to be mainly linked to Whimbrels
behaviours, Whimbrels 17 and 18 being characterised by terrestrial
roosting sites located outside of the nature reserve. Additionally,
cluster 6 was specific to the Red knot 8 that use a specific area
located on the north of the study area.

### 3.8 Comparing cluster membership between individuals

Cluster membership can be summarised for each individual to investigate
whether individuals tend to use similar or contrasting movement
patterns. The example below assumes that a table linking each telemetry
record (or sub-trajectory) to its cluster is available.

``` r

#Bar plot displaying trajectory cluster membership by individual
Count_Clust_ID<-aggregate(redtraj_LimMoez$cluster,by = list(redtraj_LimMoez$ID, redtraj_LimMoez$species,redtraj_LimMoez$cluster) , FUN = length)
Count_Clust_ID$x<-Count_Clust_ID$x/72
colnames(Count_Clust_ID)<-c("ID","Species","Cluster","Nb_Tide")

ggplot(Count_Clust_ID, aes(fill=as.factor(Cluster), y=Nb_Tide, x=ID)) +
  geom_bar(stat="identity")+
  #scale_fill_viridis_d()+
  theme_minimal(base_size = 14)+
  xlab("Individuals")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-9-1.png)

### 3.9 Analysing trajectories in movement-metric space

Geographical trajectories describe the paths followed by animals.
However, two animals may use similar geographical areas while adopting
different movement strategies. Conversely, animals may move through
different areas while showing similar movement strategies.

To explore this complementary dimension, we now consider trajectories in
a space defined by movement metrics. Each observation is described by a
set of metrics, and successive observations form a multivariate
trajectory in this second level movement metrics space.

### 3.9.1 Principal component analysis of movement metrics

Movement metrics can be correlated and may describe overlapping aspects
of movement. Principal component analysis (PCA) provides a way to
summarise their main gradients of variation.

We perform PCA on the quantitative metrics only. Individual identifiers
and time variables are retained separately so that the resulting PCA
scores can later be linked back to the original observations.

``` r

Traj_met<-Traj_metrics_LimMoez[,-c(11:12)]

sites<-Traj_met[,1]
surveys<-Traj_met[,2]


df<-Traj_met[,-c(1:2)]

res.pca <- PCA(df,  graph = FALSE)

get_eig(res.pca)
```

    ##       eigenvalue variance.percent cumulative.variance.percent
    ## Dim.1  3.5830642        44.788302                    44.78830
    ## Dim.2  1.3867960        17.334950                    62.12325
    ## Dim.3  1.2418634        15.523293                    77.64654
    ## Dim.4  0.7272597         9.090746                    86.73729
    ## Dim.5  0.5898280         7.372851                    94.11014

``` r

#plotting the factor map

fviz_pca_var(res.pca, col.var="contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE # Avoid text overlapping
)
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-10-1.png)

``` r

ind <- get_pca_ind(res.pca)

xy<-matrix(ind$coord, nrow=130,ncol=8)
```

    ## Warning in matrix(ind$coord, nrow = 130, ncol = 8): data length [650] is not a
    ## sub-multiple or multiple of the number of columns [8]

``` r

D=dist(xy)

x2<-defineTrajectories(D,sites,surveys)
```

Basic plot with tide labels and movement metrics loadings:

``` r

fviz_pca_biplot(res.pca,geom = "text")+
  theme_minimal(base_size = 14)+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-11-1.png)

The first principal components summarise the main combinations of
movement metrics. The variable map helps identify which metrics
contribute most to these gradients and whether some metrics vary in
similar or opposite directions.

### 3.9.2 Building trajectories in the movement metrics space

Each row of PCA scores represents an observation in the multivariate
movement space. We calculate distances between these score vectors and
use
[`defineTrajectories()`](https://emf-creaf.github.io/ecotraj/reference/defineTrajectories.md)
to organise them into individual temporal trajectories.

``` r

#Plotting movement metrics trajectories per individual
xypca<-as.data.frame(ind$coord[,1:3])
colnames(xypca)<-c("Dim.1","Dim.2","Dim.3")
xypca$ID<-sites
xypca$Time<-as.factor(surveys)
xypca$species<-redtraj_LimMoez$species[1:13]

data<-xypca
```

This is the second level of 2TAT: rather than measuring distances
between geographical locations, we now measure distances between
movement profiles. A large displacement in this space indicates a
substantial change in the combination of movement metrics.

The different parts of the movement metrics space were characterised by
different movement metrics describing different shorebirds behaviours.
Tidal trajectories were globally well distributed in the movement
metrics spaces showing the complementarity of movement and trajectory
metrics. Looking at individual movement metrics trajectories, some birds
showed a low variability in the way they use the space, notably
Whimbrels 15 and 19, Turnstones 8, 9 and 18, and Red knots 18 and 22.
Those birds were characterised by smallest tidal trajectories (lower
trajectory path and Spatial richness values) and a highest fidelity to
roosting sites(lower Net change values). Among those birds, while
Whimbrel 15 was characterised by the lowest movement metrics
variability, other shorebirds showing a variability in the
dispersion/concentration of their locations in thebay (Spatial Eveness,
Uniqueness and Dispersion values). Other individual such as Whimbrels 17
and 18, Red knots 8 and 12, and Turnstones 5 and 7 showed a higher
movement metrics variability pointing different spatial strategies among
the ten studied tidal trajectories.

### 3.9.3 Plotting movement-metric trajectories

We can visualise the temporal evolution of individuals in the first two
principal components. Points represent successive observations, while
lines connect observations belonging to the same individual.

``` r

ggplot(data=data,aes(x=Dim.1,y=Dim.2))+
  geom_point(aes(fill=Time, color=Time,alpha=0.5))+
  geom_path(data=data,aes(x=Dim.1,y=Dim.2,group=ID,color=Time), alpha=0.5,
            arrow = arrow(length = unit(0.20, "cm")))+
  scale_colour_viridis_d(option = "plasma")+
  scale_fill_viridis_d(option = "plasma")+
  facet_wrap(~ID)+
  theme_minimal(base_size = 14)
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-13-1.png)

The trajectory direction indicates how the movement profile changes over
time. Individuals following similar paths in PCA space may share
comparable movement dynamics, even if their geographical paths are not
identical.

### 3.9.4 Correlations between movement metrics

Finally, we inspect correlations between the original movement metrics.
This provides an additional check on redundancy and complementarity
among the variables used to describe movement.

``` r

#Movement metrics correlation
cor.mat <- round(cor(Traj_met[,-c(1:2)]),2)
head(cor.mat[, 1:6])
```

    ##           TP    NC   NCR S_Rich S_Div S_Disp
    ## TP      1.00  0.46  0.11   0.85  0.20  -0.28
    ## NC      0.46  1.00  0.86   0.57  0.27  -0.48
    ## NCR     0.11  0.86  1.00   0.21  0.24  -0.48
    ## S_Rich  0.85  0.57  0.21   1.00  0.15  -0.30
    ## S_Div   0.20  0.27  0.24   0.15  1.00  -0.07
    ## S_Disp -0.28 -0.48 -0.48  -0.30 -0.07   1.00

``` r

corrplot(cor.mat, type="upper", order="hclust", 
         tl.col="black", tl.srt=45)
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-14-1.png)

## 4. Application 2 — Comparative analyses of the use of wintering areas by brent geese along the French coast

### 4.1 Study overview

The second application compares the use of wintering areas by Brent
geese along the French coast. The input data are already expressed as
movement metrics.

The dataset contains repeated observations for eight individuals across
95 tidal cycles and several wintering sites as part of the Migratlane
research program. We use PCA after metrics standardization to build a
multivariate movement space, then analyse how individual trajectories
evolve within this space.

### 4.2 Loading movement metrics data

``` r

data(file="Traj_GF_metrics_ALL_BC")
head(Traj_GF_metrics_ALL_BC, 8)
```

    ##   ID Time        Sites       TP        NC       NCR   S_Rich    S_Div    S_Disp
    ## 1  1    1 StBrieuc_bay 1424.206  608.3783 0.4271701 108716.7 0.728988 0.4653626
    ## 2  1    2 StBrieuc_bay 2264.045  605.8916 0.2676146 238241.8 0.765522 0.5402274
    ## 3  1    3 StBrieuc_bay 1244.468  791.6760 0.6361564 127620.1 0.702828 0.4636712
    ## 4  1    4 StBrieuc_bay 1522.024  693.0984 0.4553795 198268.2 0.800002 0.3873702
    ## 5  1    5 StBrieuc_bay 1621.228  405.7482 0.2502722 136441.0 0.718895 0.5823080
    ## 6  1    6 StBrieuc_bay 2461.128  386.9500 0.1572247 254039.0 0.765319 0.4359297
    ## 7  1    7 StBrieuc_bay 1722.861 1024.6217 0.5947211 241058.7 0.735135 0.3952335
    ## 8  1    8 StBrieuc_bay 1771.075  958.2717 0.5410678 220755.6 0.799299 0.4699792
    ##      S_Eve     S_Uni
    ## 1 0.703444 0.3349305
    ## 2 0.789190 0.4318554
    ## 3 0.571871 0.2479873
    ## 4 0.639358 0.3019308
    ## 5 0.777692 0.3452861
    ## 6 0.648851 0.3451573
    ## 7 0.762005 0.4994001
    ## 8 0.737881 0.3235882

### 4.3 preparing the movement metrics data set

``` r

L_Traj_GF_metrics_ALL_BC<-melt(Traj_GF_metrics_ALL_BC,id.vars=c("ID","Time","Sites"))
```

### 4.4 PCA and trajectories in movement-metric space

We perform PCA on the movement metrics. The identifiers (`ID`), tidal
cycle (`Time`) and wintering site (`Sites`) are not included as active
quantitative variables; they are used afterwards to interpret and
display the trajectories.

``` r

Traj_BG<-Traj_GF_metrics_ALL_BC

entities<-Traj_BG[,1]
surveys<-Traj_BG[,2]
bay<-Traj_BG[,3]


df2<-Traj_BG[,-c(1:3)]

res.pca <- PCA(df2,  graph = FALSE)

fviz_pca_var(res.pca, col.var="contrib",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE # Avoid text overlapping
)
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-16-1.png)

``` r

ind <- get_pca_ind(res.pca)

xy<-matrix(ind$coord, nrow=760,ncol=5)

D=dist(xy)

xypca<-as.data.frame(ind$coord[,1:3])
colnames(xypca)<-c("Dim.1","Dim.2","Dim.3")
xypca$entities<-entities
xypca$surveys<-surveys
xypca$bay<-bay
data<-xypca
```

Plotting trajectories:

``` r

ggplot(data=data,aes(x=Dim.1,y=Dim.2))+
  geom_point(aes(fill=surveys, color=surveys,alpha=0.5))+
  scale_colour_viridis_c(option = "plasma")+
  scale_fill_viridis_c(option = "plasma")+
  facet_wrap(~entities)+
  theme_minimal()+
  theme_minimal(base_size = 14)+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 14), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-17-1.png)

The PCA axes summarise the main gradients of variation in movement
strategies. The trajectory representation then makes it possible to
follow changes in these strategies over successive tidal cycles.

The multivariate analysis conducted in the movement metrics space showed
some contrasts among indi-viduals in the way they used the bays. Most
birds’ locations tend to be distributed along a gradient characterised
by increasing/decreasing Spatial Eveness, Uniqueness and Diversity
values and decreasing/increasing Spatial diversity and net change ratio
values. Individuals \#2, \#6, \#7 and particularly \#8 from the three
different bays were characterised by a higher variability in the
movement metrics space with some tidal trajectories characterised by
longer distance and higher areas (i.e., higher net change, trajectory
path and Spatial richness values) that lead to higher movement metrics
segment length and trajectory path values calculated within the movement
metrics space.

### 4.5 Quantifying changes and segment lengths

We calculate two complementary movement metrics trajectory descriptors
in the movement metrics space:

- **Net change** measures the distance from the initial tide to each
  subsequent tide.
- **Segment length** measures the distance between consecutive tides.

The first metric describes cumulative displacement from the starting
point; the second describes the magnitude of change between successive
observations.

``` r

x3<-defineTrajectories(D, entities, surveys)

Net_Changes<-as.data.frame(trajectoryLengths(x3, relativeToInitial = TRUE))
Net_Changes$ID<-rownames(Net_Changes)
LNet_Changes<-melt(Net_Changes[,-95], id.vars = "ID")
colnames(LNet_Changes)<-c("ID","Time","Value")
LNet_Changes$variable<-"Net_change"
LNet_Changes$Time<-sort(rep(1:94,8))

ggplot(data=LNet_Changes, aes(x=Time, y=Value, group=1, color=as.factor(ID)))+
  geom_line()+
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  facet_wrap(~ID)+
  theme_minimal()+
  theme_minimal(base_size = 14)+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 14), 
        legend.text = element_text(size=12))+
  ylab("Functional Net change")+
  xlab("N°Tide")+
  guides(color= guide_legend(title = "Individuals"))
```

    ## `geom_smooth()` using formula = 'y ~ x'

![](Introduction2TAT_files/figure-html/unnamed-chunk-18-1.png)

``` r

Segment_lengths<-as.data.frame(trajectoryLengths(x3, relativeToInitial = FALSE))
Segment_lengths$ID<-rownames(Segment_lengths)
LSegment_lengths<-melt(Segment_lengths[,-95], id.vars = "ID")
colnames(LSegment_lengths)<-c("ID","Time","Value")
LSegment_lengths$variable<-"Segment_length"
LSegment_lengths$Time<-sort(rep(1:94,8))

ggplot(data=LSegment_lengths, aes(x=Time, y=Value, group=1, color=as.factor(ID)))+
  geom_line()+
  geom_smooth(method=lm , color="red", fill="#69b3a2", se=TRUE) +
  facet_wrap(~ID)+
  theme_minimal()+
  theme_minimal(base_size = 14)+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        strip.text = element_text(size = 14), 
        legend.text = element_text(size=12))+
  ylab("Functional Segment length")+
  xlab("N°Tide")+
  guides(color= guide_legend(title = "Individuals"))
```

    ## `geom_smooth()` using formula = 'y ~ x'

![](Introduction2TAT_files/figure-html/unnamed-chunk-19-1.png)

### 4.6 Comparing cumulative path length and segment length

The cumulative sum of segment lengths corresponds to the trajectory path
through movement-metric space. Plotting it alongside the segment lengths
helps distinguish periods of large changes on how the space is used by
birds.

``` r

#Cumulative segment length values  
LSegment_lengths$valcum<-ave(LSegment_lengths$Value, LSegment_lengths$ID, FUN = cumsum)

ggplot(data = LSegment_lengths, aes(x = Time)) +
  
  # Courbe principale (par ID)
  geom_line(aes(y = Value, color = as.factor(ID))) +
  
  # Tendance (sur Value)
  geom_smooth(aes(y = Value), method = lm, color = "red", fill = "#69b3a2", se = TRUE) +
  
  # Courbe secondaire (valcum), on crée un groupe fictif pour la légende
  geom_line(aes(y = valcum / 15, linetype = "Trajectory"), color = "grey") +
  
  facet_wrap(~ID) +
  theme_minimal() +
  scale_y_continuous(
    name = "Functional segment length",
    sec.axis = sec_axis(~ . * 15, name = "Functional trajectory path")
  ) +
  
  scale_linetype_manual(name = "", values = c("Trajectory" = "solid")) +
  guides(color = guide_legend(title = "ID"))
```

    ## `geom_smooth()` using formula = 'y ~ x'

![](Introduction2TAT_files/figure-html/unnamed-chunk-20-1.png)

### 4.7 Visualising individual trajectories and wintering sites

The PCA scores can also be plotted according to wintering site. This
helps identify whether individuals occupy distinct regions of
movement-metric space, and whether their positions change over
successive tidal cycles.

``` r

fviz_pca_biplot(res.pca,geom = "point", col.ind = "grey")+
  theme_minimal(base_size = 14)+
  theme(axis.text.x= element_text(size=12),
        axis.text.y= element_text(size=12), 
        legend.text = element_text(size=12))
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-21-1.png)

``` r

Ldata2<-melt(Traj_BG, id.vars = c("ID", "Time","Sites"))


ggplot(data=Ldata2, aes(x=Time, y=value, group=1, color=as.factor(Sites)))+
  geom_point(alpha=0.5)+
  scale_fill_viridis_d()+
  geom_smooth(method=lm , color="black", fill="#69b3a2", se=TRUE) +
  facet_grid(~variable~ID, scale="free")+
  theme_minimal(base_size = 16)+
  theme(axis.text.x= element_text(size=11),
        axis.text.y= element_text(size=11), 
        strip.text = element_text(size = 13), 
        legend.text = element_text(size=12))+
  guides(color= guide_legend(title = "Sites"))+
  scale_x_continuous(name="N° Tide", limits=c(0,100), breaks=c(0,50,95))+
  ylab("")
```

    ## `geom_smooth()` using formula = 'y ~ x'

![](Introduction2TAT_files/figure-html/unnamed-chunk-21-2.png)

Trajectory metrics showed contrasting patterns in the quantitative use
of intertidal spaces among individuals. Statistical tests confirmed
differences in the movement metrics values across individual and sites
and significant trends over the study period for some individual. For
instance, individuals \#6, \#7 and \#8 from the Antioche bay were
characterised by tidal trajectories with higher net change values
indicating important changes between pairs of consecutive roosting sites
(up to 25 km for \#8) Individuals \#2 and \#5 were for example
characterised by a decreasing trend of net change ratio values
indicating less directional trajectories over the study period probably
in relation with a less exploratory and more directional behaviours. The
inverse pattern was observed for the individuals \#6 and \#8 from the
Antioche bay. In the bay of Saint-Brieuc contrasted NCR values were
observed which underlined that trajectories were more directional for
individuals \#1 than \#2. Regarding the behaviour of birds over the 95
tides, \#1 from the Bay of Saint-Brieuc displayed the most consistent
routine behaviour, with no trend in any of the metrics.

### 4.8 Correlations

As in the shorebird application, we finish by examining correlations
among movement metrics and the relationships between observations and
variables in the PCA.

``` r

cor.mat <- round(cor(Traj_BG[,-c(1:3)]),2)
head(cor.mat[, 1:6])
```

    ##           TP    NC   NCR S_Rich S_Div S_Disp
    ## TP      1.00  0.50 -0.09   0.72  0.07   0.02
    ## NC      0.50  1.00  0.52   0.81  0.18  -0.01
    ## NCR    -0.09  0.52  1.00   0.20  0.12  -0.14
    ## S_Rich  0.72  0.81  0.20   1.00  0.14   0.01
    ## S_Div   0.07  0.18  0.12   0.14  1.00   0.15
    ## S_Disp  0.02 -0.01 -0.14   0.01  0.15   1.00

``` r

corrplot(cor.mat, type="upper", order="hclust", 
         tl.col="black", tl.srt=45)
```

![](Introduction2TAT_files/figure-html/unnamed-chunk-22-1.png)

## 5. Take-home messages

The two applications illustrate how 2TAT combines geographical and
movement-metric perspectives to investigate animal movement.

- **Geographical trajectories** describe the spatial paths followed by
  individuals and allow comparisons of trajectory shape and spatial use.
- **Movement-metric trajectories** describe how geometric properties of
  movement change through time, providing a complementary view of
  behavioural strategies.
- **Combining both levels** offers a broader framework for exploring
  individual variability, differences between species and the use of
  contrasting habitats or wintering areas.

Of course, the framework is not restricted to shorebirds or Brent geese.
It can be adapted to other telemetry datasets whenever observations can
be organised into ordered trajectories and described using relevant
movement metrics.

## 6. References

Sturbois, A., De Cáceres, M., Coulomb, Y., Deschamps, J., Delacroix, R.,
de Grissac, S., Donnez, M., Fournier-Sowinski, J., Joyeux, E., Jiguet,
F., Jomat, L., Nardou, N., Rey, F., Rousseau, P., Bijleveld, A. I., and
Bocher, P. (2026). *Advancing animal movement analysis through a
Two-Level Trajectory Analysis of Telemetry data (2TAT) framework*.
Movement Ecology. <https://doi.org/10.1186/s40462-026-00736-9>

------------------------------------------------------------------------
