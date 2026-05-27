# ==============================================================================
# cheatgrass_climate_layers_provenance.R
#
# Purpose : DOCUMENTATION ONLY. Records how the two cheatgrass climate covariate
#           rasters used by 03_cheatgrass.R were derived:
#             - inputs/sweProportion.tif : proportion of days with snowpack
#             - inputs/winterRain.tif    : total winter precipitation as rain
# Project : See README.md and the associated manuscript.
# Authors : See README.md.
# Contact : Matthew C. Fitzpatrick <mfitzpatrick@umces.edu>
# License : MIT (see LICENSE)
#
# IMPORTANT
#   This script is NOT part of the reproducible workflow and is not run by
#   00_run_all.R. It is provided for transparency, to document the one-time
#   preprocessing that produced the two derived rasters in inputs/.
#
#   It cannot be run as-is: it depends on large external datasets that are not
#   redistributed in this repository, and the file paths below are specific to
#   the machine on which the preprocessing was originally performed. The
#   resulting derived rasters (inputs/sweProportion.tif, inputs/winterRain.tif)
#   are provided so that 03_cheatgrass.R can be reproduced without re-running
#   this step.
#
# Source datasets:
#   - Snow water equivalent: NSIDC SNODAS / G02158
#       https://nsidc.org/data/g02158
#   - Precipitation and tmax: Daymet v3 daily netCDFs
#
# The code below is left commented out, exactly as it was used, as a record of
# the procedure.
# ==============================================================================

#### create snow water equivalent raster (% days above 0.15 cm) ####
# See https://nsidc.org/data/g02158 for data download and details
#
# 'Envi' data files, need to load these and convert to rasters
# enviDats <- list.files(path="PATH_TO_FILES",
#                       pattern=".dat",
#                       full.names = T,
#                       recursive=T)

# run in parallel to convert envi to raster (tif)
# mclapply(enviDats, function(x){
#   from <- "PATH_TO_FILE/us_ssmv11038wS__A0024TTNATS2018013105DP001.hdr"
#   to <- gsub(".dat", ".hdr", x)
#   file.copy(from, to, overwrite = T)
#   ddd <- read.ENVI(x, headerfile = to)
#   rrr <- raster(ddd)
#   projection(rrr) <- "+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs"
#   rrr[rrr[]==-9999] <- NA
#   extent(rrr) <- c(-124.73333333333, -66.9416666666666, 24.94, 52.875)
#   writeRaster(rrr/100, gsub(".dat", "_swe_in_cm.tif", x),
#               datatype="FLT4S", overwrite=T)}, mc.cores=10)

# list of newly created tifs, need to stack & calc % days > 0.15 cm
# sweRasts <- list.files(path="PATH_TO_FILES",
#                        pattern=".tif",
#                        full.names = T,
#                        recursive=T)
# sweStack <- stack(sweRasts)

# check if swe is > 0.15 cm
# sweStack <- mclapply(1:nlayers(sweStack), function(x, rStack){
#   return(rStack[[x]]>0.15)}, rStack=sweStack, mc.cores=10)
# sweStack <- do.call(stack, sweStack)

# calc snow cover as % of days > 0.15 cm, for period 12/1/2009-4/14/2010
# swe <- sum(sweStack)/nlayers(sweStack)

# crop out portions in Canada & write to file
# extCrop <- extent(swe)
# extCrop@ymax <- 49
# swe <- crop(swe, extCrop)
# writeRaster(swe, "SAVE_PATH/sweProportion.tif",
#             overwrite=T)

#### Calculate winter rain ####
# Using daymet data for 12.1.2009-4.14.2010
# read in netCDFs as rasters & subset to 12/1/2009-4/14/2010
# precipitation
# precRast2009 <- brick("PATH_TO_FILE/daymet_v3_prcp_2009_na.nc4")
# precRast2009 <- precRast2009[[grep("X2009.12.01", names(precRast2009)):grep("X2009.12.31", names(precRast2009))]]
# precRast2010 <- brick("PATH_TO_FILE/daymet_v3_prcp_2010_na.nc4")
# precRast2010 <- precRast2010[[grep("X2010.01.01", names(precRast2010)):grep("X2010.04.14", names(precRast2010))]]
# precRast <- stack(precRast2009, precRast2010)

# tmax
# tmaxRast2009 <- brick("PATH_TO_FILE/daymet_v3_tmax_2009_na.nc4")
# tmaxRast2009 <- tmaxRast2009[[grep("X2009.12.01", names(tmaxRast2009)):grep("X2009.12.31", names(tmaxRast2009))]]
# tmaxRast2010 <- brick("PATH_TO_FILE/daymet_v3_tmax_2010_na.nc4")
# tmaxRast2010 <- tmaxRast2010[[grep("X2010.01.01", names(tmaxRast2010)):grep("X2010.04.14", names(tmaxRast2010))]]
# tmaxRast <- stack(tmaxRast2009, tmaxRast2010)

# loop through each day and calculate whether precipitation fell as snow
# or rain (if tmax > 0 deg C in that location)
# for(r in 1:nlayers(precRast)){
#   print(r)
#   tmax <- tmaxRast[[r]]>0
#   if(r==1){prec <- precRast[[r]]*tmax} else {
#     prec <- prec+precRast[[r]]*tmax
#   }
# }

# reproject winter rain raster to match swe
# swe <- raster("PATH_TO_FILE/sweProportion.tif")
# precTrans <- projectRaster(from=prec, to=swe, crs = projection(swe))
# writeRaster(precTrans, "PATH_TO_FILE/winterRain.tif",
#             overwrite=T)
