# ==============================================================================
# 03_cheatgrass.R
#
# Purpose : Cheatgrass (Bromus tectorum) population-growth analysis.
#           Fits a regression of the intrinsic rate of increase (little r) on
#           snow cover, winter rain and density, predicts and maps it across
#           the western United States, compares predictions with vegetation
#           plot observations, and computes the True Skill Statistic.
#           Produces Figure 7a, 7b and 7c.
# Project : See README.md and the associated manuscript.
# Authors : See README.md.
# Contact : Matthew C. Fitzpatrick <mfitzpatrick@umces.edu>
# License : MIT (see LICENSE)
# Inputs  : inputs/Bromus_Clean_V3_Oct-08-19.csv
#           inputs/cheatGrass_larsonTuor_2021.csv
#           inputs/sweProportion.tif, inputs/winterRain.tif
#             (see cheatgrass_climate_layers_provenance.R for how these two
#              raster layers were derived)
#           GADM administrative boundaries (downloaded to gadm/ on first run)
# Outputs : outputs/cheatGrass_little_r_Pred.tif
#           figures/FIGURE7a_bromus.png, FIGURE7b_bromus_obsPresent.png,
#           figures/FIGURE7c_bromus_obsAbsent.png
# R       : 4.5.3  (see README.md for package versions)
#
# Run with the project root as the working directory (open the .Rproj file).
# ==============================================================================

# Load libraries ---------------------------------------------------------------
library(ggplot2)
library(sf)         # spatial vector data
library(geodata)    # administrative boundaries
library(raster)
library(terra)
library(colorRamps) # rgb.tables() color ramp
library(dplyr)

# Source the True Skill Statistic function -------------------------------------
source("functions/tss.R")

# Note: the climate covariate rasters used below (inputs/sweProportion.tif and
# inputs/winterRain.tif) were derived from NSIDC snow water equivalent data and
# Daymet precipitation/temperature data. That derivation is documented, for
# transparency, in cheatgrass_climate_layers_provenance.R. It is not part of
# this reproducible workflow because it requires large external datasets that
# are not redistributed here; the derived rasters are provided in inputs/.

#### Bromus predict function & fit model ####
# FUNCTION pred_brom_lam
# predict lambda based on snow cover, precip, and density
# input: f=fitted model, new= data frame for prediction
# output: new model coefficient
pred_brom_lam <- function(new=NULL,f=model_reduced2){
  if (is.null(new)){
    x1 <- runif(10,0,1)
    x2 <- runif(10,0,200)
    x3 <- rep(0,10)
    new<- data.frame(snow_cover=x1,
                     win_precip_rain=x2,
                     density=x3)}

  z <- predict(object=f, newdata=new)
  return(z)}

#### Load & prep cheatgrass field data ####
df <- read.csv("inputs/Bromus_Clean_V3_Oct-08-19.csv",
               stringsAsFactors=FALSE)
df <- df[,-ncol(df)]                 # remove "notes" column
df_clean <- df[complete.cases(df),]  # remove 4 missing lambda
# create data frame of predictor variables
df_preds <- df_clean[,8:18]
# create response variable r from log(lambda)
df_clean$r <- log(df_clean$Lambda)

# best variables are:
# snow.cover (6), winter precip snow (7), winter precip total (11),
# winter precip rain (8), growing season precip rain (3), starting density (1)
best_preds <- df_preds[,c(6,7,11,8,3,1)]

y <- df_clean$r
x_1 <- best_preds[,1]
x_2 <- best_preds[,2]
x_3 <- best_preds[,3]
x_4 <- best_preds[,4]
x_5 <- best_preds[,5]
x_6 <- best_preds[,6]

final_df <- data.frame(r=y,
                       snow_cover=x_1,
                       win_precip_snow=x_2,
                       win_precip_tot=x_3,
                       win_precip_rain=x_4,
                       grow_seas_precip_rain=x_5,
                       density=x_6)

#### Fit model ####
model_reduced2 <- lm(data=final_df,r~poly(snow_cover, 2, raw=TRUE) +
                       poly(win_precip_rain, 2, raw=TRUE) +
                       poly(density, 1, raw=TRUE))

#### Extract raster data, predict model and map output ####
snow_cover <- raster("inputs/sweProportion.tif")
win_precip_rain <- raster("inputs/winterRain.tif")

# deal with NA values in rasters
NAs <- unique(c(which(is.na(snow_cover[])), which(is.na(win_precip_rain[]))))
snow_cover[NAs] <- NA
win_precip_rain[NAs] <- NA

# stack rasters and extract values
envPreds <- stack(snow_cover, win_precip_rain)
newData <- data.frame(raster::extract(envPreds, 1:ncell(snow_cover)), density=0,
                      cell=1:ncell(snow_cover))
newData <- na.omit(newData)
names(newData)[1:2] <- c("snow_cover", "win_precip_rain")

##### predict bromus model & assign values to raster #####
pred <- pred_brom_lam(new=newData[,1:3])
cheatgrass_r_raster <- snow_cover
cheatgrass_r_raster[newData$cell] <- pred
cheatgrass_r_raster[cheatgrass_r_raster[]<=0] <- 0#NA
names(cheatgrass_r_raster) <- "status"
writeRaster(cheatgrass_r_raster,
            filename="outputs/cheatGrass_little_r_Pred.tif",
            overwrite = TRUE)

#### Load veg plot data for cheat grass from Larson & Tuor 2021  ####
# Downs et al. [15] compiled over 24,000 field vegetation measurements in the
# historic range of sage-grouse that were collected on multiple unrelated field
# campaigns between 2001 to 2014 (Figure 1). Of these observations, 6418 are
# deemed useful based on geographic accuracy and overlap with the study area,
# completeness, and rigor of collection methods. This was further reduced to 5973
# after removing observations that had incomplete satellite data and were less 60-m
# apart (i.e., the distance of at least two pixels). Nearest-neighbor spacing of
# field observations ranged from 61 to 79,421-m with a mean distance of 1837-m.
# Most of the excluded observations are from the U.S. Department of Agriculture
# (USDA) Forest Inventory and Analysis program, which does not provide the true
# geographic location of the publicly available version of its data. All field
# data were collected from transects ranging from 25 m to 100 m in length using
# point intercept or standardized plot frame techniques.
cheatGrass_occ <- read.csv("inputs/cheatGrass_larsonTuor_2021.csv")

cheatGrass_occ <- cheatGrass_occ %>%
  # select columns of interest
  select(brte_cov, longitude_30m, latitude_30m) %>%
  # convert to sf object
  st_as_sf(coords = c("longitude_30m", "latitude_30m"), crs = 4326)

# extract cheatgrass r values at veg plot points
cheatgrass_r_values <- data.frame(terra::extract(rast(cheatgrass_r_raster),
                                                 cheatGrass_occ, bind=T,
                                                 cells=T, xy=T, ID=F)) %>%
  # Group data by raster cell (cell, x, y)
  group_by(cell, x, y) %>%
  # Then summarize the `brte_cov` and `status` columns
  summarize(
    mean_brte_cov = mean(brte_cov, na.rm = TRUE),
    # Since 'status' is numeric, we can now take the mean directly.
    status = mean(status, na.rm = TRUE),
    .groups = 'drop' # This removes the grouping so subsequent operations aren't affected
  )

cheatgrass_r_values <- unique(cheatgrass_r_values) # remove duplicate rows
# remove rows with NA values
cheatgrass_r_values <- na.omit(cheatgrass_r_values)
names(cheatgrass_r_values)[c(2,3)] <- c("lon", "lat") # rename the columns
cheatgrass_r_values$r <- cheatgrass_r_values$status # rename r column
# convert to binary status
cheatgrass_r_values$status <- ifelse(cheatgrass_r_values$status<=0, "negative", "positive")
cheatgrass_r_values$status <- factor(cheatgrass_r_values$status, levels = c("negative", "positive"))
# convert to sf object
cheatgrass_r_values <- sf::st_as_sf(cheatgrass_r_values, coords = c("lon", "lat"),
                                crs = 4326)

#### Create cheat grass maps (Figure 7 in manuscript) ####
# boundary of USA + states from geodata package
usaStates <- geodata::gadm("USA", level = 1, path=getwd())
# remove Alaska and Hawaii
usaStates <- usaStates[usaStates$NAME_1 != "Hawaii", ]
usaStates <- usaStates[usaStates$NAME_1 != "Alaska", ]
# convert to sf object
usaStates <- sf::st_as_sf(usaStates)
# simplify the geometry
usaStates <- sf::st_simplify(usaStates, dTolerance = 100)

# raster prediction plot
predPlotRaster <- cheatgrass_r_raster
predPlotRaster[predPlotRaster[]<=0] <- NA

# --- Step 1: Convert your raster to a data frame ---
# Assuming predPlotRaster is a SpatRaster object from the 'terra' package
# If it's a RasterLayer from 'raster', use raster::as.data.frame()
predPlot_df <- as.data.frame(predPlotRaster, xy = TRUE)

my_rgb_colors <- rgb.tables(1000)

#### Plot cheatgrass raster map (Figure 7a) ####
ggplot() +
  geom_tile(data = predPlot_df, aes(x = x, y = y, fill = status)) +

  # Add the sf object as an overlay
  geom_sf(data = usaStates,
          fill = NA,
          color = "black",
          linewidth = 0.25) + # No fill, black border

  annotate("text",
           x = -122, # X-coordinate (longitude) for the text position
           y = 50.5,  # Y-coordinate (latitude) for the text position
           label = "a", # text to display
           size = 16, # Font size of the text
           color = "black", # Color of the text
           fontface = "bold" # Make the text bold
  ) +

  # Ensure correct aspect ratio and alignment.
  coord_sf(
    xlim = c(-130, -102),
    ylim = c(30, 53),
    expand = FALSE # Set to FALSE to remove the small padding around the limits
  ) +

  # White background and no grid lines
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA), # White background, no border
    plot.background = element_rect(fill = "white", color = NA),   # White plot area background
    panel.grid = element_blank(), # No grid lines
    axis.title = element_blank(), # Remove axis titles
    axis.text = element_blank(), # Remove axis text for a cleaner map
    # Adjust legend position or remove if not needed
    legend.position.inside = c(0, 0),
    legend.justification = c("left", "top"),
    legend.title = element_text(size = 24, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  # Add a fill scale
  scale_fill_gradientn(colors = my_rgb_colors,
                       name = "r",
                       na.value = "white", # Make NA values transparent
                       breaks = seq(0.2, 1.0, by=0.2)) # Legend title

ggsave("figures/FIGURE7a_bromus.png",
       width = 10,
       height = 8,
       dpi = 300)

#### Plot cheatgrass occurrence map (Figure 7b = PRESENT) ####
ggplot() +
  # 1. Plot the polygon first (bottom layer)
  geom_sf(
    data = usaStates,
    fill = NA,    # Fill the polygon
    color = "black",       # Border color of the polygon
    linewidth = 0.25        # Border thickness
  ) +

  # 2. Plot the points on top of the polygon
  geom_sf(
    data = cheatgrass_r_values[which(cheatgrass_r_values$mean_brte_cov > 0),],
    aes(fill = status), # Map the factor variable to FILL for shape 21
    shape = 21,                 # Use shape 21 for filled circles with border
    size = 2,                # Size of the points
    alpha = 0.75                   # Transparency of the points
  ) +

  annotate("text",
           x = -122, # X-coordinate (longitude) for the text position
           y = 50.3,  # Y-coordinate (latitude) for the text position
           label = "b", # The actual text you want to display
           size = 16, # Font size of the text
           color = "black", # Color of the text
           fontface = "bold" # Optional: Make the text bold
  ) +

  # 4. Set the coordinate system
  coord_sf(
    xlim = c(-125, -102),
    ylim = c(25, 52),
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
    legend.text = element_text(size = 12),
    # Adjust size of legend keys
    legend.key.size = unit(0.5, "cm") # You can adjust this value (e.g., 0.5, 1, 2 cm)
  ) +
  # This section is for making legend points larger
  guides(fill = guide_legend(override.aes = list(size = 3))) +  # Adjust 'size' as needed for legend points
  # Reverse the color scheme for categorical 'status'
  scale_fill_manual(
    values = c("positive" = "#F8766D", "negative" = "#00BFC4")
  )

ggsave("figures/FIGURE7b_bromus_obsPresent.png",
       width = 10,
       height = 8,
       dpi = 300)

#### Plot cheatgrass occurrence map (Figure 7c = ABSENT) ####
ggplot() +
  # 1. Plot the polygon first (bottom layer)
  geom_sf(
    data = usaStates,
    fill = NA,    # Fill the polygon
    color = "black",       # Border color of the polygon
    linewidth = 0.25        # Border thickness
  ) +

  # 2. Plot the points on top of the polygon
  geom_sf(
    data = cheatgrass_r_values[which(cheatgrass_r_values$mean_brte_cov == 0),],
    aes(fill = status), # Map the factor variable to FILL for shape 21
    shape = 24,                 # Use shape 21 for filled circles with border
    size = 2,                # Size of the points
    alpha = 0.75                   # Transparency of the points
  ) +

  annotate("text",
           x = -122, # X-coordinate (longitude) for the text position
           y = 50.3,  # Y-coordinate (latitude) for the text position
           label = "c", # The actual text you want to display
           size = 16, # Font size of the text
           color = "black", # Color of the text
           fontface = "bold" # Optional: Make the text bold
  ) +

  # 4. Set the coordinate system
  coord_sf(
    xlim = c(-125, -102),
    ylim = c(25, 52),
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
    legend.text = element_text(size = 12),
    # Adjust size of legend keys
    legend.key.size = unit(0.5, "cm") # You can adjust this value (e.g., 0.5, 1, 2 cm)
  ) +
  # This section is for making legend points larger
  guides(fill = guide_legend(override.aes = list(size = 3))) +  # Adjust 'size' as needed for legend points
  # Reverse the color scheme for categorical 'status'
  scale_fill_manual(
    values = c("positive" = "#F8766D", "negative" = "#00BFC4")
  )

ggsave("figures/FIGURE7c_bromus_obsAbsent.png",
       width = 10,
       height = 8,
       dpi = 300)

#### Validate predictions: True Skill Statistic (TSS) ####
# Compare observed cheatgrass occurrence (presence/absence from the veg plots)
# with predicted population increase (little r > 0). calculate_tss() is defined
# in functions/tss.R, sourced at the top of this script.
observed_values <- cheatgrass_r_values$mean_brte_cov
observed_values <- ifelse(observed_values > 0, 1, 0)  # Convert to binary (0 or 1)
predicted_values <- cheatgrass_r_values$r
predicted_values <- ifelse(predicted_values > 0, 1, 0)  # Convert to binary (0 or 1)

# Calculate the TSS
tss_value <- calculate_tss(observed_values, predicted_values)

# Print the result
print(paste("The True Skill Statistic (TSS) is:", round(tss_value, 4)))
