# Brent Geese movement metrics metrics

This data sets was computed by A.Sturbois from the raw telemetry data
from 8 individual of Brent goose (Branta bernicla) accross 95 tides
events in three sites along the french English channel and Atlantic
coastline Movement metrics were calculated using the longitude and
latitudes variables at the scale of each tide event for each individual.
Birds were caught and tagged as part of the Migratlane research
programme by Rousseau P., Jomat L., Rey F., Coulomb Y., Deschamps J.,
Delacroix R., de Grissac S., Sturbois A., Jiguet F., Bocher P. Movement
metrics were computed using 'ecotraj' functions, and the indices
proposed by Cucherousset et Villéger to quantify isotopic diversity and
calculated here with spatial variables (i.e. x and y).

## Format

An object of class data frame composed of 760 observations of 11
variables:

- ID:

  Variable indicating the number of the individual and ranging from 1 to
  8

- Time:

  Number of the tide, ranging from 1 to 95

- Sites:

  Three study sites: StBrieuc_bay, Morlaix_bay, Antioche_bay

- TP:

  Trajectory path defined as the the total distance traveled over a
  given period.Reflects the extent of movement

- NC:

  Net change defined as the the overall displacement of an individual
  over the study or period of interest

- NCR:

  Net change ratio defined as a proxy of the movement efficiency (high =
  directional movement and low = localised movement (e.g.,foraging))

- S_Rich:

  Spatial richness defined as the total area used by an organism

- S_Div:

  Spatial divergence indicating whether locations are concentrated near
  the centre (low) or near edges high)

- S_Disp:

  Spatial dispersion measuring the overall spatial dispersion. Reflects
  the variability in spatial use

- S_Eve:

  Spatial evenness evaluating the regularity of the spatial
  distribution: 1 = evenly distributed; 0 = clustered

- S_Uni:

  Spatial Uniqueness measuring location isolation: 0=redudant,
  1=isolated

## References

Sturbois, A., De Cáceres, M., Coulomb, Y., Deschamps, J., Delacroix, R.,
de Grissac, S., Donnez, M., Fournier-Sowinski, J., Joyeux, E., Jiguet,
F., Jomat, L., Nardou, N., Rey, F., Rousseau, P., Bijleveld, A. I., &
Bocher, P. (2026). Advancing animal movement analysis through a
Two-Level Trajectory Analysis of Telemetry data (2TAT) framework.
Movement Ecology. https://doi.org/10.1186/s40462-026-00736-9

## Author

A. Sturbois
