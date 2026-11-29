# ====================================================
# Script Name: SnowpatchAnalysis_AB.R
# Course: FRST_V 538 2026W T1
# Author: Alexandre Beauchemin
# Date Created: 2026-11-27
# Last Modified: 2026-11-27
# Description: 
# Dependencies: 
# ====================================================


#### SETUP ----

library("tidyverse")
library("CDSE")
library("sf")
library("terra")
library("rsi")

#### DATA EXPORT ----

# Defining AOIs

# 1. Authenticate with your CDSE OAuth credentials
token <- GetOAuthToken(
  id = "sh-aef9e62b-0bbf-40f8-bc2d-5cdbbbeb8915",
  secret = "MXJ8GvxMRUlCwOJoDluylg3vmNw8XPVTG0vMsIzODwkyb8CRwKg9qy47QooRS7zccmE1b6sYRXsNntYMljgpeK"
)

# 2. Define your AOI (replace with st_read("your_aoi.geojson") if loading a file)
# Read AOI polygon exported from QGIS
aoi <- st_read("/Users/alexandrebeauchemin/SnowpatchHub/AOI_coordinates_test_AB.geojson")

# Filter for only AOI ID=1
aoi <- aoi %>% filter(id==1)

# Check CRS
st_crs(aoi)


# 3. Search the catalog for available scenes in your date range
scenes <- SearchCatalog(
  aoi = aoi,
  from = "2016-05-01",
  to = "2026-09-30",
  collection = "sentinel-2-l2a",
  with_geometry = FALSE,
  token = token
)

# Filter by cloud cover (e.g., < 20%) and extract unique acquisition dates
clean_scenes <- scenes[scenes$tileCloudCover < 5, ]
clean_scenes <- clean_scenes %>% mutate(
  year = lubridate::year(as.Date(acquisitionDate)),
  month = lubridate::month(as.Date(acquisitionDate))
) %>% filter(month %in% c(5,6,7,8,9))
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
    "/Users/alexandrebeauchemin/SnowpatchHub/sentinel_imagery",
    paste0("S2_L2A_", d, ".tif")
  )
  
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




#### DATA PREPARATION ----


#### ANALYSIS ----