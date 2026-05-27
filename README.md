# Code and data for: *Demographic and physiological models of Hutchinson's fundamental niche predict the occurrence of non-native species*

<!--
  PLACEHOLDERS TO COMPLETE BEFORE ARCHIVING are written as [FILL IN: ...].
  Search this file (and CITATION.cff) for "FILL IN" and replace each one.
  The remaining placeholders are: the corresponding author's email, the
  Zenodo archive DOI, and the published article DOI (all assigned later).
-->

This repository contains the R code and data needed to reproduce the analyses
and figures in the associated manuscript, submitted to *Biogeography*.

The analysis models the **intrinsic rate of population increase ("little *r*")**
of three invasive species as a function of climate, maps where *r* > 0 (the
population can grow), and compares those predictions with occurrence records:

| Species | Common name | Driver | Manuscript Figures |
|---|---|---|---|
| *Ceratitis capitata* | Medfly | Monthly temperature | 3a, 3b, S1 |
| *Passer domesticus* | House sparrow | Breeding-season temperature | 5a, 5b |
| *Bromus tectorum* | Cheatgrass | Snow cover, winter rain, density | 7a, 7b, 7c |

The modeling approach is a simplified implementation of Gotelli & Ellison
(2002, 2006).


## Title and authors

- **Manuscript title:** Demographic and physiological models of Hutchinson's
  fundamental niche predict the occurrence of non-native species
- **Authors:** Nicholas J. Gotelli, Matthew C. Fitzpatrick, Cory Merow,
  Julie L. Lockwood, Leigh Boardman, Jesse S. Krause, Jennifer A. Lau,
  Michael J. Angilletta Jr., Alden B. Griffith, Michael E. Loik,
  Daniel Simberloff, and Laura A. Meyerson
- **Corresponding author:** Nicholas J. Gotelli, Department of Biology,
  University of Vermont, Burlington, VT 05405, USA — (ngotelli@uvm.edu)
- **Lead coder / data steward:** Matthew C. Fitzpatrick (mfitzpatrick@umces.edu),
  Appalachian Lab, University of Maryland Center for Environmental Science
- **Journal:** *Biogeography*
- **Article DOI:** [FILL IN: once assigned]


## How to cite

Please cite **both** the manuscript and this archived code/data deposit:

- *Manuscript:* Gotelli, N.J., M.C. Fitzpatrick, C. Merow, J.L. Lockwood,
  L. Boardman, J.S. Krause, J.A. Lau, M.J. Angilletta Jr., A.B. Griffith,
  M.E. Loik, D. Simberloff, and L.A. Meyerson. (2026). Demographic and
  physiological models of Hutchinson's fundamental niche predict the
  occurrence of non-native species. *Biogeography*. [FILL IN: article DOI].
- *Code and data:* Gotelli, N.J., M.C. Fitzpatrick, C. Merow, J.L. Lockwood,
  L. Boardman, J.S. Krause, J.A. Lau, M.J. Angilletta Jr., A.B. Griffith,
  M.E. Loik, D. Simberloff, and L.A. Meyerson. (2026). Code and data for
  "Demographic and physiological models of Hutchinson's fundamental niche
  predict the occurrence of non-native species" (Version 1.0.0) [Data set].
  Zenodo. DOI: 10.5281/zenodo.20415202.

See `CITATION.cff` for machine-readable citation metadata.


## Repository contents (file manifest)

```
gotelli.et.al.invasionModels/
├── 00_run_all.R                          Master script: runs 01–03 in order
├── 01_medfly.R                           Medfly analysis  → Figs 3a, 3b, S1
├── 02_house_sparrow.R                    House sparrow analysis → Figs 5a, 5b
├── 03_cheatgrass.R                       Cheatgrass analysis → Figs 7a, 7b, 7c
├── cheatgrass_climate_layers_provenance.R  Documentation only (see note below)
├── functions/
│   ├── matrix_functions.R                Matrix population model functions
│   └── tss.R                             True Skill Statistic function
├── inputs/                               Input data (see Data Dictionary)
│   ├── Bromus_Clean_V3_Oct-08-19.csv
│   ├── cheatGrass_larsonTuor_2021.csv
│   ├── houseSparrow_eBirdEBD_03282025.csv
│   ├── medFly_GBIF_07232025.csv
│   ├── sweProportion.tif
│   └── winterRain.tif
├── outputs/                              Predicted "little r" rasters (generated)
│   ├── medFly_little_r_Pred.tif
│   ├── houseSparrow_little_r_Pred.tif
│   └── cheatGrass_little_r_Pred.tif
├── figures/                              Manuscript figures (generated)
│   ├── FIGURE3a_medfly.png  FIGURE3b_medfly.png  FIGURE_S1_medfly.png
│   ├── FIGURE5a_houseSparrow.png  FIGURE5b_houseSparrow.png
│   └── FIGURE7a_bromus.png  FIGURE7b_bromus_obsPresent.png  FIGURE7c_bromus_obsAbsent.png
├── gotelli.et.al.invasionModels.Rproj    RStudio project file
├── README.md                             This file
├── LICENSE                               MIT License (code)
├── LICENSE-data.txt                      CC BY 4.0 License (data)
└── CITATION.cff                          Machine-readable citation metadata

Created automatically at run time, not included in the archive (git-ignored):
├── climate/                              WorldClim climate data (downloaded)
└── gadm/                                 GADM administrative boundaries (downloaded)
```

**Note on `cheatgrass_climate_layers_provenance.R`:** this script is *not* part
of the reproducible workflow. It documents, for transparency, how the two
cheatgrass climate rasters (`inputs/sweProportion.tif` and
`inputs/winterRain.tif`) were derived from external NSIDC and Daymet datasets.
Those derived rasters are provided in `inputs/`, so the workflow does not need
to re-run this step.


## How to reproduce

1. **Open the project.** Open `gotelli.et.al.invasionModels.Rproj` in RStudio.
   This sets the working directory to the project root; all paths in the
   scripts are relative to that root.
2. **Install the required R packages** (see *Software environment* below):

   ```r
   install.packages(c("ggplot2", "sf", "geodata", "raster", "terra",
                       "colorRamps", "dplyr", "purrr", "popbio"))
   ```

3. **Run the analysis.** Either run the master script:

   ```r
   source("00_run_all.R")
   ```

   or run the three per-species scripts individually, in any order — each is
   self-contained:

   ```r
   source("01_medfly.R")
   source("02_house_sparrow.R")
   source("03_cheatgrass.R")
   ```

4. **Outputs.** Predicted "little *r*" rasters are written to `outputs/` and
   figures to `figures/`. `writeRaster()` and `ggsave()` overwrite existing
   files, so a rerun regenerates everything.

### Notes on reproducibility

- **Internet is required on the first run.** `00_run_all.R` first downloads
  the WorldClim monthly temperature data into `climate/` and the GADM
  administrative boundaries into `gadm/`. Both folders are git-ignored and are
  deliberately excluded from the archive — they are reproducibly re-downloaded
  on first run. Subsequent runs reuse the cached downloads.
- **The analysis is deterministic** — it uses no random number generation, so
  no random seed is needed and reruns give identical results.
- **Figures were finalized manually.** As noted in the script comments, the
  published figures were given minor cosmetic edits in Photoshop (mainly legend
  repositioning and minor masking). Figures produced directly by the scripts
  are otherwise identical in content but may differ slightly in legend
  placement.
- **"little *r*" vs. lambda.** Some variables and comments in the code refer to
  `lambda`. As documented in a code comment in `01_medfly.R` (the "NJG Note"),
  the medfly values (`emp_lam`) are in fact values of the intrinsic rate of
  increase *r* taken from the original source paper, and are mapped as *r*
  without a log transformation.


## Software environment

Analyses were run with:

- **R** 4.5.3 (2026-03-11)
- **Platform / OS:** macOS, Apple Silicon (`aarch64-apple-darwin`)

R package versions:

| Package    | Version | Used for |
|------------|---------|----------|
| ggplot2    | 4.0.0   | Plotting / maps |
| sf         | 1.0.21  | Vector spatial data |
| geodata    | 0.6.2   | WorldClim climate data, GADM boundaries |
| raster     | 3.6.32  | Raster handling |
| terra      | 1.8.86  | Raster handling, value extraction |
| colorRamps | 2.3.4   | `rgb.tables()` color ramp |
| dplyr      | 1.1.4   | Data manipulation |
| purrr      | 1.1.0   | Functional iteration (matrix model) |
| popbio     | 2.8     | Population matrix model (`lambda()`) |
| parallel   | (base)  | Parallel raster prediction; ships with R |

To capture the exact environment on your own machine, run
`utils::sessionInfo()` (or `devtools::session_info()` if `devtools` is
installed) and save the output alongside this README.


## Data dictionary

### `inputs/Bromus_Clean_V3_Oct-08-19.csv`
Cheatgrass demographic field data: per-plot finite rate of increase and
associated climate variables. 148 rows; 19 columns; comma-separated.
Used by `03_cheatgrass.R` to fit the cheatgrass growth model (response
`r = log(Lambda)`).

| Column | Description |
|---|---|
| Dataset | Source dataset / study name |
| Block | Sampling or experimental block |
| Dataset Block | Combined dataset + block identifier |
| Snow | Snow treatment / category |
| Year | Start year of the population transition |
| Ending Year | End year of the population transition |
| Lambda | Finite rate of population increase (λ); ratio of population sizes (unitless) |
| Starting Density | Initial cheatgrass density (plants m⁻²) |
| Grow Season Precip Snow | Growing-season precipitation falling as snow (mm) |
| Grow Season Precip Rain | Growing-season precipitation falling as rain (mm) |
| Grow Season DD all days | Growing-season degree-days, all days (°C·day) |
| Grow Season Precip Total | Total growing-season precipitation (mm) |
| Snow Cover | Proportion of days with snow cover (0–1) |
| Winter Precip Snow | Winter precipitation falling as snow (mm) |
| Winter Precip Rain | Winter precipitation falling as rain (mm) |
| Winter DD no snowpack | Winter degree-days on days without snowpack (°C·day) |
| Winter DD all days | Winter degree-days, all days (°C·day) |
| Winter Precip Total | Total winter precipitation (mm) |
| Notes | Free-text notes (dropped during analysis) |

### `inputs/cheatGrass_larsonTuor_2021.csv`
Vegetation-plot dataset from Larson & Tuor (2021) (field data originally
compiled by Downs et al.). 6,418 rows; 669 columns; comma-separated.
`03_cheatgrass.R` uses only the three columns below.

| Column | Description |
|---|---|
| brte_cov | *Bromus tectorum* (cheatgrass) cover at the plot (percent) |
| latitude_30m | Plot latitude (decimal degrees, WGS84 / EPSG:4326) |
| longitude_30m | Plot longitude (decimal degrees, WGS84 / EPSG:4326) |

The remaining 666 columns are remote-sensing and 30-year climate-normal
covariates (Landsat/WELD/MODIS bands, NDVI, tmax/tmin/ppt normals) that are
**not used** in this analysis. See Larson & Tuor (2021) for their full
documentation.

### `inputs/houseSparrow_eBirdEBD_03282025.csv`
House sparrow occurrence locations, derived from the eBird Basic Dataset (EBD).
Downloaded 2025-03-28. This is a **highly derived product**: the raw eBird
records have been reduced to the unique occupied grid-cell center coordinates
at WorldClim 2.5-arc-minute resolution. 191,103 rows; 2 columns;
comma-separated.

| Column | Description |
|---|---|
| x | Longitude of grid-cell center (decimal degrees, WGS84 / EPSG:4326) |
| y | Latitude of grid-cell center (decimal degrees, WGS84 / EPSG:4326) |

### `inputs/medFly_GBIF_07232025.csv`
GBIF occurrence download for *Ceratitis capitata*. Downloaded 2025-07-23.
402 rows; 50 columns; **tab-separated**. Standard GBIF / Darwin Core fields.
`01_medfly.R` uses only the columns below; records with
`coordinateUncertaintyInMeters` > 5000 m are filtered out.

| Column | Description |
|---|---|
| decimalLongitude | Longitude (decimal degrees, WGS84 / EPSG:4326) |
| decimalLatitude | Latitude (decimal degrees, WGS84 / EPSG:4326) |
| coordinateUncertaintyInMeters | Coordinate uncertainty (meters) |

GBIF download DOI: <https://doi.org/10.15468/dl.r4ttzx>

### `inputs/sweProportion.tif`
Raster (GeoTIFF). Proportion (0–1) of days between 1 Dec 2009 and 14 Apr 2010
on which snow water equivalent exceeded 0.15 cm. Derived from NSIDC SNODAS
data (dataset G02158). CRS: WGS84 (EPSG:4326). See
`cheatgrass_climate_layers_provenance.R`.

### `inputs/winterRain.tif`
Raster (GeoTIFF). Total winter precipitation (1 Dec 2009 – 14 Apr 2010) falling
as rain — i.e. precipitation on days with maximum temperature > 0 °C — in mm.
Derived from Daymet v3 daily data; reprojected to match `sweProportion.tif`.
See `cheatgrass_climate_layers_provenance.R`.

### `outputs/*.tif`
Single-layer rasters (GeoTIFF) of the **predicted intrinsic rate of increase
("little *r*")**, generated by the scripts. The single layer is named
`status`; values > 0 indicate a predicted positive population growth rate.

| File | Species | Extent |
|---|---|---|
| medFly_little_r_Pred.tif | Medfly | Florida and the Caribbean |
| houseSparrow_little_r_Pred.tif | House sparrow | North and Central America |
| cheatGrass_little_r_Pred.tif | Cheatgrass | Western United States |


## Data sources and provenance

| Dataset | Source | Notes |
|---|---|---|
| Medfly life tables | Vargas et al. (2000), *Ann. Entomol. Soc. Am.* 93: 75–81 | Transition matrices / *r* values, entered in `01_medfly.R` |
| Medfly occurrences | GBIF | DOI <https://doi.org/10.15468/dl.r4ttzx>, downloaded 2025-07-23 |
| House sparrow thermal limits | Kendeigh (1976), *Ecology* 57: 509–519 | Spline min/opt/max temperatures |
| House sparrow occurrences | eBird Basic Dataset, Cornell Lab of Ornithology | Downloaded 2025-03-28; provided here as a derived grid-cell product |
| Cheatgrass demography | Griffith (2010); Griffith & Loik (2010) — demographic study near Mammoth Lakes, California | `Bromus_Clean_V3_Oct-08-19.csv` |
| Cheatgrass occurrences | Larson & Tuor (2021); compiled by Downs et al. | `cheatGrass_larsonTuor_2021.csv` |
| Monthly temperature | WorldClim 2.1 (2.5 arc-minute) | Downloaded at run time via `geodata` |
| Administrative boundaries | GADM 4.1 | Downloaded at run time via `geodata` |
| Snow water equivalent | NSIDC SNODAS, dataset G02158 | Source for `sweProportion.tif` |
| Winter precipitation | Daymet v3 | Source for `winterRain.tif` |


## Licensing

- **Code** (the R scripts): MIT License — see `LICENSE`.
- **Data** (the contents of `inputs/` and `outputs/`): Creative Commons
  Attribution 4.0 International (CC BY 4.0) — see `LICENSE-data.txt`.

Third-party datasets retain their own terms of use; please credit the original
sources listed above.


## Archiving

The permanent, citable archive of this work is on Zenodo. GitHub is not a
permanent archive; cite the Zenodo DOI rather than the GitHub URL.

To create the archive (see <https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content>):

1. Make the GitHub repository public.
2. Link the repository to Zenodo (<https://zenodo.org/account/settings/github/>).
3. Create a tagged **Release** on GitHub (e.g. `v1.0.0`). Zenodo will
   automatically archive a snapshot and mint a DOI.
4. Add the Zenodo DOI to this README, to `CITATION.cff`, and to the
   manuscript's Data/Code Availability Statement.

**Suggested Data/Code Availability Statement for the manuscript:**

> The R code and data needed to reproduce all analyses and figures are openly
> available in a Zenodo archive at DOI: 10.5281/zenodo.20415202. The code is licensed
> under the MIT License and the data under CC BY 4.0. Medfly occurrence records
> were obtained from GBIF (<https://doi.org/10.15468/dl.r4ttzx>); house sparrow
> occurrences are derived from the eBird Basic Dataset.


## Reference

This repository was organized following the British Ecological Society's
*Guide to Reproducible Code* (2025).
