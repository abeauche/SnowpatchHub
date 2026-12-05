# ====================================================
# Script Name: QHI_Snowmelt_mapping_AB.R
# Course: FRST_V 538 2026W T1
# Author: Alexandre Beauchemin
# Date Created: 2026-11-20
# Last Modified: 2026-12-04
# Description: This script first uses the Sentinel Hub API to export Sentinel-2 L2A 
# imagery and calculate NDSI values for the entirety of Qikiqtaruk-Herschel Island 
# from April 2016 to October 2026. It then estimates snow melt-out date (SMOD) for 
# every pixel and every year in the study area and period, and calculates average 
# melt-out date over the 11-year period. The output is a TIFF file with three layers
# corresponding to average SMOD, standard deviation, and proportion of snow persistence
# at the end of the season for each pixel.
# Methodology partially adapted from Domínguez-Aguilar et al. (2026).
# Dependencies: QHI_no_lakes_AB.geojson. Packages: tidyverse, CDSE, sf, terra, rsi
# Outputs: snow_timeseries_QHI.csv, meltout_summary_QHI.tif
# ====================================================


#### SETUP ----

library(tidyverse)
library(CDSE)
library(sf)
library(terra)
library(rsi)


#### PART 1: SENTINEL 2 DATA EXPORT (Shared with "SnowpatchAnalysis_AB.R" script) ----

## Access the Sentinel Hub API from the Copernicus Data Space Ecosystem (CDSE) to export Sentinel 2 imagery

# Authenticate using CDSE OAuth credentials obtained from CDSE dashboard
token <- GetOAuthToken(
  id = "sh-aef9e62b-0bbf-40f8-bc2d-5cdbbbeb8915",
  secret = "MXJ8GvxMRUlCwOJoDluylg3vmNw8XPVTG0vMsIzODwkyb8CRwKg9qy47QooRS7zccmE1b6sYRXsNntYMljgpeK"
)

# Define AOI (Areas of Interest) using .geojson file exported from QGIS
aoi <- st_read("/Users/alexandrebeauchemin/SnowpatchHub/outputs/QHI_no_lakes_AB.geojson") # Whole island polygon

# Check CRS to make sure it is WGS 84 / UTM zone 7N (EPSG:32607)
st_crs(aoi)
# Coordinate Reference System:
#   User input: WGS 84 / UTM zone 7N 

# Search Copernicus catalog for available scenes in study date range
scenes <- SearchCatalog(
  aoi = aoi,
  from = "2016-04-01",
  to = "2026-10-31",
  collection = "sentinel-2-l2a",
  with_geometry = FALSE,
  token = token
)

# Filter by cloud cover (< 10%) and extract target dates
clean_scenes <- scenes %>% 
  filter(tileCloudCover < 10) %>% # We chose a conservative 10% cover threshold to prevent having misidentification of clouds as snow
  mutate(
    year = lubridate::year(as.Date(acquisitionDate)),
    month = lubridate::month(as.Date(acquisitionDate))
  ) %>% 
  filter(month %in% c(3,4,5,6,7,8,9,10)) # We selected months from March to September based on the average snowfree period in the region. March 2016 did not have a scene with cloud cover <10
dates <- as.Date(clean_scenes$acquisitionDate)

# Obtain NDSI index from rsi package (Required for Sentinel Hub API)
ndsi_index <- rsi::spectral_indices() %>%
  filter(short_name == "NDSI") # The x argument in the MakeEvalScript() function below requires the short_name of a spectral index of rsi::spectral_indices()

# Generate a Sentinel Hub API evaluation script, and combine into a character string
evalscript <- MakeEvalScript( # This function generates a JavaScript used for calculating a spectral index using the imagery specified in the constellation argument
  x = ndsi_index, 
  constellation = "sentinel-2"
)
evalscript_string <- paste(evalscript, collapse = "\n") # The script argument of the GetIMage() function requires a character string of length one. Alternatively, the previous output could
# have been saved as a separate file and directly read into the function.

# Loop through each date and use GetImage() to download a cropped GeoTIFF
for (d in as.character(dates)) {
  
  out_file <- file.path( # Assign path and determine naming structure for output files
    "/Users/alexandrebeauchemin/SnowpatchHub/data/sentinel_imagery_QHI",
    paste0("S2_L2A_", d, ".tif") # Label each output file as S2_L2A_yyyy-mm-dd.tif
  )
  
  if (file.exists(out_file)) { 
    file.remove(out_file) # We added this step to prevent the function stopping completely upon detecting a pre-existing file if re-running this step is required.
  } 
  
  GetImage(
    aoi = aoi,
    time_range = c(d, d),
    collection = "sentinel-2-l2a",
    script = evalscript_string,
    file = out_file,
    format = "image/tiff",
    resolution = 20, # Sentinel-2 L2A has a resolution of 20m for band 11 (and 10m for band 3), so NDSI is calculated at this resolution
    mask = TRUE, # The output only contains the data included in the AOI and not the entire scene to reduce file size
    token = token, 
    
  )
}


#### PART 2: EXPLORATORY ANALYSIS (Plotting whole island snowmelt trajectories, data quality control, and threshold assessment) ----

# Create a list of all .tif files in the output folder
files <- list.files(
  "/Users/alexandrebeauchemin/SnowpatchHub/data/sentinel_imagery_QHI",
  pattern = "\\.tif$",
  full.names = TRUE
)

# Sanity check: Read in one file to confirm GetImage() function worked well. In parallel, these can also be imported into QGIS and visually inspected there.
test_raster <- rast(files[1])

test_raster # Summary information for raster
nlyr(test_raster) # Number of layers should be 1 (NDSI output calculated directly)
cellSize(test_raster, unit = "m") # Pixel size is 400.122/400.146 sq m, or 0.0004 sq km.

# NDSI threshold for snow classification
ndsi_threshold <- 0.35 # We initially set a 0.4 threshold and then adjusted to 0.35 after cross-referencing with imagery. 0.36 is the max value for 2026-08-05 which does have snow.

# Process each image to extract values for number of snow covered pixels, total number of valid pixels, and proportion of snow covered pixels
snow_results <- lapply(files, function(f) { # Define function applying the following steps to each raster included in files list
  
  # Read NDSI raster
  ndsi <- rast(f)
  
  # Classify pixels classified as snow/no snow
  snow_pixel <- ifel(
    ndsi > ndsi_threshold,
    1,
    0
  )
  
  # Sum all snow pixels
  total_snow_pixel <- global(
    snow_pixel, "sum", na.rm = TRUE
  )[1, 1]
  
  # Classify pixels as valid/invalid (if pixel value is NA)
  valid_pixel <- ifel(
    !is.na(ndsi),
    1,
    0
  )
  
  # Sum all valid pixels
  total_valid_pixel <- global(
    valid_pixel, "sum", na.rm = TRUE
  )[1, 1]
  
  
  # Extract acquisition date from filename
  date <- as.Date(
    sub("^S2_L2A_(.*)\\.tif$", "\\1", basename(f))
  )
  
  data.frame( # Output values as a data frame, as follows:
    date = date,
    snow_pixel_count = total_snow_pixel,
    valid_pixel_count = total_valid_pixel,
    snow_cover_percent = 100 * total_snow_pixel / total_valid_pixel
  )
})

# Combine results
snow_timeseries <- bind_rows(snow_results) %>%
  arrange(date) # Arrange by date for easier inspection

head(snow_timeseries) # Quick check

# Create columns for year and doy
snow_timeseries <- snow_timeseries %>% mutate(
  year = lubridate::year(date),
  doy = lubridate::yday(date))

# Filter out outlier/invalid observations as identified through visual analysis
snow_timeseries_filtered <- snow_timeseries %>% filter(!date %in% as.Date(c(
  "2024-06-11", # for all three
  "2023-03-05", # whole island
  "2023-07-30", # wildfire smoke, whole island
  "2019-10-26" # glitch in southeast corner of island
)))

# Quick visualization
ggplot(snow_timeseries_filtered, aes(x = doy, y = snow_cover_percent, colour = as.factor(year))) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line() +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Year"
  ) +
  theme_classic() +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 230)) # Narrow date interval focusing on snowmelt start to end

# Save file as csv, add site information
snow_timeseries_filtered <- snow_timeseries_filtered %>%
  mutate(site = "QHI_whole_island")
# write_csv(snow_timeseries_filtered, "/Users/alexandrebeauchemin/SnowpatchHub/outputs/snow_timeseries_QHI.csv")



#### PART 3: RASTER ANALYSIS ----

# Define function parameters 
ndsi_dir <- "/Users/alexandrebeauchemin/SnowpatchHub/data/sentinel_imagery_QHI" # Folder with NDSI outputs from section 1
years <- 2016:2026
win_start <- "03-01" # Define the start of the window of interest. Visual inspection of NDSI outputs showed that in isolated cases, SMOD could occur in March.
win_end <- "08-30" # Define the end of the window of interest. I decided to crop summer to August 30 to prevent early autumn snowfall from impacting calculations of SMOD. 
ndsi_threshold  <- 0.35 # Should already be defined earlier, but if skipping exploratory analysis, redefine here
require2 <- TRUE # This parameter ensures isolated mid-season snowfall events don't impact estimated SMOD by requiring that the scene immediately before the last scene with snow present also have snow. 

## SMOD (snow melt-out date) pixel calculation
# Define a function that estimates melt_out date, date range for melt-out, snow persistence, absence of snow across the entire time series, and number of valid observations
melt_fun <- function(x, doy, require2 = TRUE) {
  
  # Count all valid observations for a pixel
  ok <- !is.na(x)
  n  <- sum(ok)
  if (n < 2) return(c(NA, NA, NA, NA, n)) # Filter out values for pixels with less than 2 valid observations
  s <- x[ok]; d <- doy[ok]
  
  # Create vector with sequence of TRUE or FALSE values for every pixel depending on snow presence
  snow_idx <- which(s == 1) # Create vector for each pixel with series of TRUE if snow is present or FALSE if not
  if (length(snow_idx) == 0) return(c(NA, NA, 0, 1, n)) # Logic check, all pixels should have snow detected at one point, unless a pixel was already snow-free in the first observation
  
  # Only retain snow pixel observations that were preceded by other snow observations
  if (require2) { # Filter out isolated snow detections by only retaining observations that are preceded by another snow observation
    confirmed <- snow_idx[vapply(snow_idx, function(i) {
      (i > 1 && s[i - 1] == 1)
    }, logical(1))]
    if (length(confirmed) > 0) snow_idx <- confirmed # Replace snow index with only valid pixel observations (previous pixel also being snowy) 
  }
  
  # Identify whether snow persisted until the end of the time series for the pixel
  last <- max(snow_idx)
  if (last == length(s)) return(c(NA, NA, 1, 0, n))     
  
  # Obtain last date with snow pixel index == TRUE (lo) and the first snow-free date (hi)
  lo <- d[last]; hi <- d[last + 1]
  c((lo + hi) / 2, hi - lo, 0, 0, n) # Estimate SMOD as the middle doy between these two dates and calculate the date range over which it could have occurred
}


## Define a function that processes each year individually, applying the above-defined melt_fun()
process_year <- function(yr) {
  files <- list.files(ndsi_dir, pattern = "^S2_L2A_\\d{4}-\\d{2}-\\d{2}\\.tif$", full.names = TRUE) # This is redundant from the exploratory analysis section, but I initially worked on this in a separate file
  dates <- as.Date(sub("^S2_L2A_(\\d{4}-\\d{2}-\\d{2})\\.tif$", "\\1", basename(files)), "%Y-%m-%d") # Extract date from each filename
  keep  <- dates >= as.Date(paste0(yr, "-", win_start)) & # For each date, identify whether it falls within the bounded window specified above
    dates <= as.Date(paste0(yr, "-", win_end))
  files <- files[keep]; dates <- dates[keep] # Only retain target dates
  o <- order(dates); files <- files[o]; dates <- dates[o] # Sort images chronologically
  if (length(files) < 3) { warning("Too few scenes in ", yr); return(NULL) } # Confirming that sufficient observations fall within the bounded window for each year
  
  ndsi <- rast(files) # Load all selected rasters as a multi-layer SpatRaster
  snow <- ifel(ndsi > ndsi_threshold, 1, 0) # Convert all NDSI layers as snow (1)/no snow (0) based on threshold
  doy  <- as.numeric(format(dates, "%j")) # Convert date to doy
  
  out <- app(snow, melt_fun, doy = doy, require2 = require2) # Apply previously defined melt_fun() to each pixel, naming and returning output layer
  names(out) <- c("melt_doy", "bracket_days", "persists", "no_snow_seen", "n_valid")
  out
}

# Test function on a single year (2026), inspect output in QGIS
test <- process_year(2026)
# writeRaster(test, "/Users/alexandrebeauchemin/SnowpatchHub/outputs/meltout_QHI_2026.tif", overwrite = TRUE)

# Apply function to all years in the dataset, naming outputs according to their year
res <- lapply(years, process_year) # Apply sequentially for all years 2016:2026
names(res) <- years 
res <- res[!vapply(res, is.null, logical(1))] # Remove any year where process_year() returned NULL

# Save raster output for each successful year
# for (yr in names(res)) writeRaster(res[[yr]], sprintf("/Users/alexandrebeauchemin/SnowpatchHub/outputs/meltout_QHI_%s.tif", yr), overwrite = TRUE)


## Summarize outputs across all successful years

# Filter melt-out estimates by uncertainty
max_bracket <- 14 # Only retain observations for which the date range surrounding the estimated melt-out date (reflecting uncertainty) is 14 days or less
melt_stack <- rast(lapply(res, function(r) ifel(r$bracket_days <= max_bracket, r$melt_doy, NA))) # Combine all year rasters into one single multi-layer raster. Replace pixel values with NA if bracket_days > 14
names(melt_stack) <- names(res)

# Calculate summary statistics for estimated SMOD and snow persistence
melt_mean <- mean(melt_stack, na.rm = TRUE)
melt_sd <- stdev(melt_stack, na.rm = TRUE)
persist_freq <- mean(rast(lapply(res, function(r) r$persists)), na.rm = TRUE) # Extract the persists layer from each raster, calculate the proportion of years in which snow was still detected in the final image.

# Combine and export
summary_r <- c(melt_mean, melt_sd, persist_freq)
names(summary_r) <- c("melt_mean", "melt_sd", "persist_freq")
# writeRaster(summary_r, "/Users/alexandrebeauchemin/SnowpatchHub/outputs/meltout_summary_QHI.tif", overwrite = TRUE)

