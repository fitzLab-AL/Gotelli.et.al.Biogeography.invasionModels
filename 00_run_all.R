# ==============================================================================
# 00_run_all.R
#
# Purpose : Master script. Reproduces the full analysis by running the three
#           per-species scripts in order. Each species script is also fully
#           self-contained and can be run on its own.
# Project : See README.md and the associated manuscript.
# Authors : See README.md.
# Contact : Matthew C. Fitzpatrick <mfitzpatrick@umces.edu>
# License : MIT (see LICENSE)
# R       : 4.5.3  (see README.md for package versions)
#
# How to reproduce
#   1. Open gotelli.et.al.invasionModels.Rproj in RStudio. This sets the
#      working directory to the project root, which all paths are relative to.
#   2. Install the required packages (listed in README.md).
#   3. Run this script (e.g. source("00_run_all.R")).
#
# Notes
#   - An internet connection is required on the first run. This script first
#     downloads the WorldClim climate data into climate/ and the GADM
#     administrative boundaries into gadm/. Both folders are git-ignored and
#     are not part of the archive. Subsequent runs reuse the cached downloads.
#   - Outputs are written to outputs/ and figures to figures/.
# ==============================================================================

# ---- Download climate data (first run only) ---------------------------------
# WorldClim monthly mean-temperature data are required by 01_medfly.R and
# 02_house_sparrow.R. They are (down)loaded here into climate/, which is
# git-ignored and deliberately NOT included in the archive: the files are large
# and are reproducibly retrieved from the WorldClim server. worldclim_global()
# downloads only if the data are not already present, so reruns are fast. The
# per-species scripts also call worldclim_global() and simply reuse these
# cached files, so each script still runs correctly on its own.
library(geodata)
message("=== Downloading / loading WorldClim climate data into climate/ ===")
invisible(worldclim_global(var = "tavg", res = 2.5, path = getwd()))

# ---- Download administrative boundaries (first run only) --------------------
# GADM country and state boundaries used by the three species scripts. Like the
# climate data above, they are (down)loaded into gadm/, which is git-ignored and
# deliberately NOT included in the archive. gadm() downloads only data that are
# not already cached, so reruns are fast. The per-species scripts also call
# gadm() and simply reuse these cached files, so each script still runs on its
# own.
message("=== Downloading / loading GADM administrative boundaries into gadm/ ===")
gadm_countries <- c("USA", "Canada", "Mexico", "Guatemala", "Honduras",
                    "El Salvador", "Nicaragua", "Costa Rica", "Panama", "Cuba",
                    "Dominican Republic", "Puerto Rico", "Jamaica",
                    "Trinidad and Tobago", "Bahamas", "Haiti")
invisible(lapply(gadm_countries,
                 function(x) gadm(x, level = 0, path = getwd())))
invisible(gadm("USA", level = 1, path = getwd()))  # USA states: medfly & cheatgrass

message("=== 01_medfly.R ===")
source("01_medfly.R")

message("=== 02_house_sparrow.R ===")
source("02_house_sparrow.R")

message("=== 03_cheatgrass.R ===")
source("03_cheatgrass.R")

message("=== Done. Outputs in outputs/ ; figures in figures/ ===")
