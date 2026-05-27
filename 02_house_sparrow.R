# ==============================================================================
# 02_house_sparrow.R
#
# Purpose : House sparrow (Passer domesticus) population-growth analysis.
#           Builds a temperature-performance spline, predicts the intrinsic
#           rate of increase (little r) for the breeding season, maps it
#           across North and Central America, and compares predictions with
#           eBird occurrence records. Produces Figure 5a and Figure 5b.
# Project : See README.md and the associated manuscript.
# Authors : See README.md.
# Contact : Matthew C. Fitzpatrick <mfitzpatrick@umces.edu>
# License : MIT (see LICENSE)
# Inputs  : inputs/houseSparrow_eBirdEBD_03282025.csv
#           WorldClim monthly mean temperature (downloaded to climate/ on first run)
#           GADM administrative boundaries (downloaded to gadm/ on first run)
# Outputs : outputs/houseSparrow_little_r_Pred.tif
#           figures/FIGURE5a_houseSparrow.png, FIGURE5b_houseSparrow.png
# R       : 4.5.3  (see README.md for package versions)
#
# Run with the project root as the working directory (open the .Rproj file).
# ==============================================================================
#
# Spline function for curve fitting to Jesse Krause's data on house sparrow
# growth. This model creates a function based on physiological estimates of
# minimum, maximum, and optimal temperatures for performance from:
#   Kendeigh, S.C. 1976. Latitudinal trends in the metabolic adjustments of
#   the house sparrow. Ecology 57: 509-519.
#
# The maximum r is set at 0.50, slightly higher than the largest value
# calculated from the spreadsheets that Jesse sent. However, for this
# particular model, the actual value is arbitrary and does not affect the
# appearance of the map, just the scaling. The optimum temperature does affect
# the appearance of the contours, but the most important issue is the max and
# min values because these determine the areas where dN/dt > 0.
#
# 02 July 2021 - updated spline function to include new limits after
# discussion with Jesse.
# ------------------------------------------------------------------------------

# Load libraries ---------------------------------------------------------------
library(ggplot2)
library(sf)         # spatial vector data
library(geodata)    # administrative boundaries and WorldClim climate data
library(raster)
library(terra)
library(colorRamps) # rgb.tables() color ramp
library(dplyr)

#### spline functions for curve fitting ####
# create spline function
# x = min, optimal, and max temperature (C)
# y = estimated r at each temperature
# this function updated with new values from Jesse 2 July 2021
r_function <- splinefun(x=c(8,17,24),
                        y=c(0,0.6,0),
                        method="monoH.FC")

# create a vector of temperatures
Temperature <- seq(0,30)

# get estimated growth rates from function
r <- r_function(Temperature)

# plot results
plot(x=Temperature,y=r)

#### load mean monthly temperature ####
# worldclim_global() downloads the WorldClim data to climate/ on the first run,
# then loads it from that cache. 00_run_all.R pre-downloads it; running this
# script on its own downloads it here instead. Either way the data are loaded
# into 'tmean', which the rest of this script requires.
tmean <- worldclim_global(var = "tavg", res = 2.5, path = getwd())
# crop to North America
tmean <- crop(tmean, extent(-200,-55,10,80))
names(tmean) <- paste0("tmean", 1:12)
# mean temp during breeding season (march-june)
tmean_bs <- mean(tmean[[3]], tmean[[4]], tmean[[5]], tmean[[6]])
names(tmean_bs) <- "tmean_bs"

# get NA IDs, etc for calcs and mapping
mask <- tmean_bs
mask <- mask>-1000
nas <- which(is.na(mask[]))
getEm <- which(mask[]==1)

#### apply r function to tmean ####
tmean_bs.vect <- tmean_bs[getEm]
growthPred <- r_function(tmean_bs.vect$tmean_bs)

#### create and save raster prediction ####
housesparrow_r_raster <- tmean_bs
housesparrow_r_raster[getEm] <- growthPred
pos <- housesparrow_r_raster
neg <- pos<0
neg[neg[]==0] <- NA
pos <- pos>0
housesparrow_r_raster <- housesparrow_r_raster*pos
housesparrow_r_raster[housesparrow_r_raster[]==0] <- NA
names(housesparrow_r_raster) <- "status"
writeRaster(housesparrow_r_raster,
            filename="outputs/houseSparrow_little_r_Pred.tif",
            overwrite = TRUE)

#### load eBird EBD data for house sparrow ####
houseSparrowEBD <- read.csv("inputs/houseSparrow_eBirdEBD_03282025.csv")
names(houseSparrowEBD) <- c("lon", "lat")
houseSparrowEBD <- data.frame(houseSparrowEBD) %>%
  # convert to sf object
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

#### extract house sparrow r values at eBird points ####
housesparrow_r_values <- data.frame(terra::extract(housesparrow_r_raster,
                                                   houseSparrowEBD,
                                                   cells=T,
                                                   xy=T, ID=F))
housesparrow_r_values <- unique(housesparrow_r_values) # remove duplicate rows
names(housesparrow_r_values)[c(3,4)] <- c("lon", "lat") # rename the columns
housesparrow_r_values$r <- housesparrow_r_values$status
# convert to binary status
housesparrow_r_values$status <- ifelse(is.na(housesparrow_r_values$status), "negative", "positive")
housesparrow_r_values$status <- factor(housesparrow_r_values$status, levels = c("negative", "positive"))
# convert to sf object
housesparrow_r_values <- sf::st_as_sf(housesparrow_r_values, coords = c("lon", "lat"),
                                crs = 4326)

#### Create house sparrow maps (Figure 5 in manuscript) ####
# boundary of USA + states from geodata package
usa <- geodata::gadm("USA", level = 0, path=getwd())
usa <- sf::st_as_sf(usa)

# boundary of Canada
canada <- geodata::gadm("Canada", level = 0, path=getwd())
canada <- sf::st_as_sf(canada)

# boundary of central american countries
mexico <- geodata::gadm("Mexico", level = 0, path=getwd())
mexico <- sf::st_as_sf(mexico)
guatemala <- geodata::gadm("Guatemala", level = 0, path=getwd())
guatemala <- sf::st_as_sf(guatemala)
honduras <- geodata::gadm("Honduras", level = 0, path=getwd())
honduras <- sf::st_as_sf(honduras)
el_salvador <- geodata::gadm("El Salvador", level = 0, path=getwd())
el_salvador <- sf::st_as_sf(el_salvador)
nicaragua <- geodata::gadm("Nicaragua", level = 0, path=getwd())
nicaragua <- sf::st_as_sf(nicaragua)
costa_rica <- geodata::gadm("Costa Rica", level = 0, path=getwd())
costa_rica <- sf::st_as_sf(costa_rica)
panama <- geodata::gadm("Panama", level = 0, path=getwd())
panama <- sf::st_as_sf(panama)
# combine all central american countries into a single sf object
central_america <- rbind(mexico, guatemala, honduras, el_salvador, nicaragua,
                         costa_rica, panama)

# boundaries of Caribbean islands
cuba <- geodata::gadm("Cuba", level = 0, path=getwd())
cuba <- sf::st_as_sf(cuba)
dominican_republic <- geodata::gadm("Dominican Republic", level = 0, path=getwd())
dominican_republic <- sf::st_as_sf(dominican_republic)
puerto_rico <- geodata::gadm("Puerto Rico", level = 0, path=getwd())
puerto_rico <- sf::st_as_sf(puerto_rico)
jamaica <- geodata::gadm("Jamaica", level = 0, path=getwd())
jamaica <- sf::st_as_sf(jamaica)
trinidad_and_tobago <- geodata::gadm("Trinidad and Tobago", level = 0, path=getwd())
trinidad_and_tobago <- sf::st_as_sf(trinidad_and_tobago)
bahamas <- geodata::gadm("Bahamas", level = 0, path=getwd())
bahamas <- sf::st_as_sf(bahamas)
haiti <- geodata::gadm("Haiti", level = 0, path=getwd())
haiti <- sf::st_as_sf(haiti)

# combine all Caribbean islands into a single sf object
caribbean_islands <- rbind(cuba, haiti, dominican_republic, puerto_rico,
                           jamaica, trinidad_and_tobago, bahamas)

# combine canada and usa into a single sf object
polys <- rbind(usa, canada, central_america, caribbean_islands)

# simplify the geometry
polys <- sf::st_simplify(polys, dTolerance = 1000)

#### plot house sparrow prediction map (Figure 5a) ####
# raster prediction plot
predPlotRaster <- housesparrow_r_raster
predPlotRaster[predPlotRaster[]<=0] <- NA

# --- Step 1: Convert your raster to a data frame ---
# Assuming predPlotRaster is a SpatRaster object from the 'terra' package
# If it's a RasterLayer from 'raster', use raster::as.data.frame()
predPlot_df <- as.data.frame(predPlotRaster, xy = TRUE)

my_rgb_colors <- rgb.tables(1000)

# --- Step 2: Plot the raster and sf object ---
ggplot() +
  # Add the raster using geom_raster (more efficient for rasters)
  # Ensure 'prediction_value' is the correct column name from your data frame conversion
  geom_tile(data = predPlot_df, aes(x = x, y = y, fill = status)) +

  # Add the sf object as an overlay
  geom_sf(data = polys,
          fill = NA,
          color = "black",
          linewidth = 0.25) + # No fill, black border

  annotate("text",
           x = -125, # X-coordinate (longitude) for the text position
           y = 58,  # Y-coordinate (latitude) for the text position
           label = "a", # The actual text you want to display
           size = 16, # Font size of the text
           color = "black", # Color of the text
           fontface = "bold" # Optional: Make the text bold
  ) +

  # This ensures correct aspect ratio and alignment.
  coord_sf(
    xlim = c(-130, -40),
    ylim = c(0, 60),
    expand = FALSE # Set to FALSE to remove the small padding around the limits
  ) +

  # Customize theme for white background and no grid lines
  theme_minimal() + # Start with a minimal theme
  theme(
    panel.background = element_rect(fill = "white", color = NA), # White background, no border
    plot.background = element_rect(fill = "white", color = NA),   # White plot area background
    panel.grid = element_blank(), # No grid lines
    axis.title = element_blank(), # Optional: Remove axis titles
    axis.text = element_blank(), # Optional: Remove axis text for a cleaner map
    # Optional: Adjust legend position or remove if not needed
    legend.position.inside = c(0, 0), # Or "none" if you don't want a legend
    legend.justification = c("left", "top"),
    legend.title = element_text(size = 24, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  # Add a fill scale for your raster values (adjust as needed for your data type)
  scale_fill_gradientn(colors = my_rgb_colors,
                       name = "r") # Customize legend title

# remove legend & remove some areas in the Caribbean using Photoshop
ggsave("figures/FIGURE5a_houseSparrow.png", width = 10, height = 8, dpi = 300)

#### plot house sparrow occurrence map (Figure 5b) ####
# create data frame for plotting with geometry
housesparrow_r_values <- housesparrow_r_values %>%
  mutate(
    x = st_coordinates(.)[, "X"], # Extract X coordinate
    y = st_coordinates(.)[, "Y"]  # Extract Y coordinate
  ) %>%
  st_drop_geometry()

# plot
ggplot() +
  # Add the raster using geom_tile
  geom_tile(data=housesparrow_r_values, aes(x = x, y = y, fill = status)) +

  # Add the sf object as an overlay
  geom_sf(data = polys,
          fill = NA,
          color = "black",
          linewidth = 0.25) + # No fill, black border

  annotate("text",
           x = -125, # X-coordinate (longitude) for the text position
           y = 57,  # Y-coordinate (latitude) for the text position
           label = "b", # The actual text you want to display
           size = 16, # Font size of the text
           color = "black", # Color of the text
           fontface = "bold" # Optional: Make the text bold
  ) +

  # This ensures correct aspect ratio and alignment.
  coord_sf(
    xlim = c(-130, -40),
    ylim = c(0, 60),
    expand = FALSE # Set to FALSE to remove the small padding around the limits
  ) +

  # Customize theme for white background and no grid lines
  theme_minimal() + # Start with a minimal theme
  theme(
    panel.background = element_rect(fill = "white", color = NA), # White background, no border
    plot.background = element_rect(fill = "white", color = NA),   # White plot area background
    panel.grid = element_blank(), # No grid lines
    axis.title = element_blank(), # Optional: Remove axis titles
    axis.text = element_blank(), # Optional: Remove axis text for a cleaner map
    # Optional: Adjust legend position or remove if not needed
    legend.position.inside = c(0, 0), # Or "none" if you don't want a legend
    legend.justification = c("left", "top"),
    legend.title = element_text(size = 24, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  # Reverse the color scheme for categorical 'status'
  scale_fill_manual(
    values = c("positive" = "#F8766D", "negative" = "#00BFC4")
  )

# edited in Photoshop to move legend
ggsave("figures/FIGURE5b_houseSparrow.png", width = 10, height = 8, dpi = 300)
