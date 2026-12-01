# ====================================================
# Script Name: SnowpatchAnalysis_AB.R
# Course: FRST_V 538 2026W T1
# Author: Alexandre Beauchemin
# Date Created: 2026-11-27
# Last Modified: 2026-12-01
# Description: 
# Dependencies: 
# ====================================================


#### SETUP ----

library(tidyverse)
library(CDSE)
library(sf)
library(terra)
library(rsi)
library(ggpmisc)


library(mgcv) # UNSURE IF WILL BE NECESSARY
library(purrr)
library(minpack.lm)


#### DATA EXPORT ----

# 1. Authenticate using CDSE (Copernicus Data Space Ecosystem) OAuth credentials
token <- GetOAuthToken(
  id = "sh-aef9e62b-0bbf-40f8-bc2d-5cdbbbeb8915",
  secret = "MXJ8GvxMRUlCwOJoDluylg3vmNw8XPVTG0vMsIzODwkyb8CRwKg9qy47QooRS7zccmE1b6sYRXsNntYMljgpeK"
)

# 2. Define AOIs (Areas of Interest) using .geojson file exported from QGIS
aoi <- st_read("/Users/alexandrebeauchemin/SnowpatchHub/outputs/AOI_coordinates_AB.geojson")

# 2.1. Filter for only AOI ID=1
aoi <- aoi %>% filter(id==1)

# Check CRS
st_crs(aoi)

# 3. Search Copernicus catalog for available scenes in date range
scenes <- SearchCatalog(
  aoi = aoi,
  from = "2016-04-01",
  to = "2026-09-30",
  collection = "sentinel-2-l2a",
  with_geometry = FALSE,
  token = token
)

# Filter by cloud cover (< 10%) and extract unique acquisition dates
clean_scenes <- scenes[scenes$tileCloudCover < 10, ]
clean_scenes <- clean_scenes %>% mutate(
  year = lubridate::year(as.Date(acquisitionDate)),
  month = lubridate::month(as.Date(acquisitionDate))
) %>% filter(month %in% c(4,5,6,7,8,9)) # included April to September
dates <- as.Date(clean_scenes$acquisitionDate)

# 4. Generate an Evalscript for your desired bands (returns raw reflectance as FLOAT32)
indices <- rsi::spectral_indices()
# Find NDSI
ndsi_index <- indices[indices$short_name == "NDSI", ]

# Generate Evalscript
evalscript <- MakeEvalScript(
  x = ndsi_index,
  constellation = "sentinel-2"
)

# Combine individual lines into one character string
evalscript_string <- paste(evalscript, collapse = "\n")

# 5. Loop through each date and download a cropped multiband GeoTIFF
for (d in as.character(dates)) {
  
  out_file <- file.path(
    "/Users/alexandrebeauchemin/SnowpatchHub/data/sentinel_imagery_QHI1_10",
    paste0("S2_L2A_", d, ".tif")
  )
  
  if (file.exists(out_file)) {
    file.remove(out_file)
  } # running into troubles with the function stopping if it detects a prexisting file
  
  GetImage(
    aoi = aoi,
    time_range = c(d, d),
    collection = "sentinel-2-l2a",
    script = evalscript_string,
    file = out_file,
    format = "image/tiff",
    resolution = 20,
    mask = TRUE,
    token = token, 
    
  )
}


#### DATA PREPARATION & QUALITY CONTROL ----



#### ANALYSIS ----

# Create a list of files
files <- list.files(
  "/Users/alexandrebeauchemin/SnowpatchHub/data/sentinel_imagery_QHI1_10",
  pattern = "\\.tif$",
  full.names = TRUE
)

# Read in one file to confirm GetImage() function worked well
test_raster <- rast(files[1])

test_raster
nlyr(test_raster)
names(test_raster)
