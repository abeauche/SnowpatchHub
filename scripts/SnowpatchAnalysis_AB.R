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
library(broom)


library(mgcv) # UNSURE IF WILL BE NECESSARY
library(purrr)
library(minpack.lm)


#### SENTINEL 2 DATA EXPORT ----

## Access the Sentinel Hub API from the Copernicus Data Space Ecosystem (CDSE) to export Sentinel 2 imagery

# Authenticate using CDSE OAuth credentials
token <- GetOAuthToken(
  id = "sh-aef9e62b-0bbf-40f8-bc2d-5cdbbbeb8915",
  secret = "MXJ8GvxMRUlCwOJoDluylg3vmNw8XPVTG0vMsIzODwkyb8CRwKg9qy47QooRS7zccmE1b6sYRXsNntYMljgpeK"
)

# Define AOIs (Areas of Interest) using .geojson file exported from QGIS
aoi <- st_read("/Users/alexandrebeauchemin/SnowpatchHub/outputs/AOI_coordinates_AB.geojson")

# Filter for only AOI ID=1 (eventually, update code to loop through different AOIs)
aoi <- aoi %>% filter(id==1)

# Check CRS to make sure it is WGS 84 / UTM zone 7N (EPSG:32607)
st_crs(aoi)
# Coordinate Reference System:
#   User input: WGS 84 / UTM zone 7N 

# Search Copernicus catalog for available scenes in date range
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
  filter(tileCloudCover < 10) %>% # I chose a conservative 10% cover threshold to avoid having clouds be misidentified as snow
  mutate(
    year = lubridate::year(as.Date(acquisitionDate)),
    month = lubridate::month(as.Date(acquisitionDate))
) %>% 
  filter(month %in% c(4,5,6,7,8,9,10)) # I selected months from April to September based on average snowfree period
dates <- as.Date(clean_scenes$acquisitionDate)

# Obtain NDSI index from rsi package (Required for Sentinel Hub API)
ndsi_index <- rsi::spectral_indices() %>%
  filter(short_name == "NDSI")

# Generate a Sentinel Hub API Evalscript, and combine into a character string
evalscript <- MakeEvalScript(
  x = ndsi_index,
  constellation = "sentinel-2"
)
evalscript_string <- paste(evalscript, collapse = "\n")

# Loop through each date and use GetImage() to download a cropped GeoTIFF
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


#### SENTINEL 2 DATA PREPARATION & QUALITY CONTROL ----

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
cellSize(test_raster, unit = "km") # pixel size is 396.807594 sq m, or 0.000397 sq km.

# NDSI threshold for snow classification
ndsi_threshold <- 0.35 # determine what cutoff is most appropriate, cross reference with imagery --> 0.36 is the max value for 2026-08-05 which does have snow, 0.3 might be appropriate 

# Process each image to extract values for snow covered area, snow covered pixels, total valid area, and total number of valid pixels
snow_results <- lapply(files, function(f) {
  
  # Read NDSI raster
  ndsi <- rast(f)
  
  # Calculate area of each pixel (km²)
  pixel_area <- cellSize(ndsi, unit = "km")
  
  # Area classified as snow
  snow_area <- ifel(
    ndsi > ndsi_threshold,
    pixel_area,
    0
  )
  
  # Total snow-covered area
  total_snow <- global(
    snow_area, "sum", na.rm = TRUE
  )[1, 1]
  
  # Pixels classified as snow
  snow_pixel <- ifel(
    ndsi > ndsi_threshold,
    1,
    0
  )
  
  # Total snow pixels
  total_snow_pixel <- global(
    snow_pixel, "sum", na.rm = TRUE
  )[1, 1]
  
  # Total area with valid NDSI observations
  valid_area <- ifel(
    !is.na(ndsi),
    pixel_area,
    NA
  )
  
  total_valid <- global(
    valid_area, "sum", na.rm = TRUE
  )[1, 1]
  
  # Total pixels with valid NDSI observations
  valid_pixel <- ifel(
    !is.na(ndsi),
    1,
    0
  )
  
  total_valid_pixel <- global(
    valid_pixel, "sum", na.rm = TRUE
  )[1, 1]
  
  
  # Extract acquisition date from filename
  date <- as.Date(
    sub("^S2_L2A_(.*)\\.tif$", "\\1", basename(f))
  )
  
  data.frame(
    date = date,
    snow_area_km2 = total_snow,
    valid_area_km2 = total_valid,
    snow_cover_percent = 100 * total_snow / total_valid,
    snow_pixel_count = total_snow_pixel,
    valid_pixel_count = total_valid_pixel
  )
})

# Combine results
snow_timeseries <- bind_rows(snow_results) |>
  arrange(date)

head(snow_timeseries)

# Create columns for year and doy
snow_timeseries <- snow_timeseries %>% mutate(
  year = lubridate::year(date),
  doy = lubridate::yday(date))

# Filter out outlier observations as identified through visual analysis
snow_timeseries_filtered <- snow_timeseries %>% filter(!date %in% as.Date(c(
  "2026-06-20",
  "2024-06-11",
  "2022-06-08"#,
  # "2018-09-26"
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


#### ECCC CLIMATE DATA PREPARATION

## HERSCHEL ISLAND Meteorological Station (ECCC)

# Read downloaded file
QHI <- read_csv("/Users/alexandrebeauchemin/SnowpatchHub/data/ECCC_climate_data_QHI/climate-daily.csv")

# Mutate to assign OCT-DEC to appropriate winter year (should be included in calculating winter temperatures for following year), and define seasons according to Myers-Smith et al. (2019)
QHI <- QHI %>% mutate(
  WINTER_YEAR = if_else(LOCAL_MONTH >= 10, LOCAL_YEAR + 1, LOCAL_YEAR)
) %>% mutate(SEASON = case_when(
  LOCAL_MONTH %in% c(10, 11, 12, 1, 2, 3) ~ "Winter",
  LOCAL_MONTH %in% c(4, 5) ~ "Spring",
  LOCAL_MONTH %in% c(6, 7) ~ "Summer",
  LOCAL_MONTH %in% c(8, 9) ~ "Autumn"
)
)

# Summarize statistics by season and inspect
seasonal_temp_QHI <- QHI %>%
  group_by(LOCAL_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE)),
    .groups = "drop"
  )
# This dataset has large gaps, notably, the entirety of 2026. To fill these gaps, I was thinking of using a nearby ECCC meteorological stations (Komakuk), which has a published model to relate it to Qikiqtaruk data.
# Unfortunately, the Komakuk ECCC meteorological station has even larger gaps compared to this one. Instead, I will use the Inuvik one, which is more reliable but further. 


## INUVIK CLIMATE Meteorological Station (ECCC)

# Read downloaded file
inuvik <- read_csv("/Users/alexandrebeauchemin/SnowpatchHub/data/ECCC_climate_data_inuvik/climate-daily.csv")

# Mutate to assign OCT-DEC to appropriate winter year (should be included in calculating winter temperatures for following year), and define seasons according to Myers-Smith et al. (2019)
inuvik <- inuvik %>% mutate(
  WINTER_YEAR = if_else(LOCAL_MONTH >= 10, LOCAL_YEAR + 1, LOCAL_YEAR)
) %>% mutate(SEASON = case_when(
  LOCAL_MONTH %in% c(10, 11, 12, 1, 2, 3) ~ "Winter",
  LOCAL_MONTH %in% c(4, 5) ~ "Spring",
  LOCAL_MONTH %in% c(6, 7) ~ "Summer",
  LOCAL_MONTH %in% c(8, 9) ~ "Autumn"
)
)

# Summarize statistics by season and inspect
seasonal_temp_inuvik <- inuvik %>%
  group_by(LOCAL_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE)),
    .groups = "drop"
  )
# This is a much more complete dataset

# Combine datasets
temp_comparison <- QHI %>% select(
  "LOCAL_DATE", "LOCAL_YEAR", "LOCAL_MONTH", "LOCAL_DAY", "MEAN_TEMPERATURE", "SEASON"
) %>%
  inner_join(
    inuvik,
    by = c("LOCAL_DATE", "LOCAL_YEAR", "LOCAL_MONTH", "LOCAL_DAY", "SEASON"),
    suffix = c("_QHI", "_Inuvik")
  )



# Group data by season
season_groups <- temp_comparison %>%
  group_by(SEASON)

# Fit separate linear regression model relating temperature observations in Qikiqtaruk-Herschel Island to Inuvik according to season. I expect that the relationship between the climate at HERSCHEL and INUVIK differs according to the season (milder winters, but also milder summers).
models <- group_map(
  season_groups,
  ~ lm(MEAN_TEMPERATURE_QHI ~ MEAN_TEMPERATURE_Inuvik,
       data = .x)
)

# Assign correct season names
names(models) <- as.character(group_keys(season_groups)$SEASON)

# Print summary for each seasonal model and inspect
lapply(models, summary)

# Extract coefficients from each model
model_coefficients <- lapply(models, tidy) %>%
  bind_rows(.id = "SEASON") %>%
  select(SEASON, term, estimate) %>%
  tidyr::pivot_wider(
    names_from = term,
    values_from = estimate
  )

# Mutate to obtain equation
model_coefficients <- model_coefficients %>%
  mutate(
    equation = paste0(
      "y = ",
      round(`(Intercept)`, 2),
      " + ",
      round(MEAN_TEMPERATURE_Inuvik, 2),
      "x"
    )
  )

# Quick visualization using ggplot and geom_smooth(method = "lm", about the same outputs)
ggplot(temp_comparison, aes(x = MEAN_TEMPERATURE_Inuvik, y = MEAN_TEMPERATURE_QHI, colour = as.factor(SEASON))) +
  geom_point(size=0.2) +
  geom_smooth(size = 0.7, method = lm, se=TRUE) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    colour = "black"
  ) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(
      paste(eq.label, rr.label, p.value.label, sep = "*`,`~")
    )),
    parse = TRUE
  ) +
  labs(
    x = "Daily mean temperature (Inuvik) (°C)",
    y = "Daily mean temperature (Herschel Island) (°C)",
    colour = "Season") +
  theme_classic()


# Interpolate missing dates in the QHI dataset using this set of models
daily_temp_QHI_interpolated <- temp_comparison %>%
  group_by(SEASON) %>%
  group_modify(~ {
    model <- lm(
      MEAN_TEMPERATURE_QHI ~ MEAN_TEMPERATURE_Inuvik,
      data = .x,
      na.action = na.exclude
    )
    
    .x %>%
      mutate(
        MEAN_TEMPERATURE_QHI_FILLED = if_else(
          is.na(MEAN_TEMPERATURE_QHI),
          predict(model, newdata = .x),
          MEAN_TEMPERATURE_QHI
        )
      )
  }) %>%
  ungroup()

# Aggregate and summarize by season
seasonal_temp_QHI_interpolated <- daily_temp_interpolated %>%
  group_by(WINTER_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE_QHI_FILLED, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE_QHI_FILLED)),
    .groups = "drop"
  )

# Aggregate by year
yearly_temp_QHI_interpolated <- daily_temp_interpolated %>%
  group_by(WINTER_YEAR) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE_QHI_FILLED, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE_QHI_FILLED)),
    .groups = "drop"
  )

# Filter out winter year 2027 as it is incomplete
daily_temp_QHI_interpolated <- daily_temp_QHI_interpolated %>%
  filter(!WINTER_YEAR == 2027)
seasonal_temp_QHI_interpolated <- seasonal_temp_QHI_interpolated %>%
  filter(!WINTER_YEAR == 2027)
yearly_temp_QHI_interpolated <- yearly_temp_QHI_interpolated %>%
  filter(!WINTER_YEAR == 2027)

# Aggregate spring and summer temperatures together
spring_summer_temp_QHI_interpolated <- seasonal_temp_QHI_interpolated %>%
  filter(SEASON %in% c("Spring", "Summer")) %>%
  group_by(WINTER_YEAR) %>%
  summarise(
    mean_temperature = weighted.mean(
      mean_temperature,
      w = n,
      na.rm = TRUE
    ),
    n = sum(n, na.rm = TRUE),
    .groups = "drop"
  )

# Quick visualization for sanity check
ggplot(seasonal_temp_QHI_interpolated, aes(x = WINTER_YEAR, y = mean_temperature, colour = as.factor(SEASON))) +
  geom_point() +
  theme_classic()


#### ANALYSIS ----

## PRELIMINARY EXPLORATION: Visualizing snowmelt patterns in relation to Spring/Summer temperatures

# Joining snowmelt data with Spring/Summer temperature averages. I expect that the shape of this curve is most influenced by the temperatures in this period because Spring/Summer encompasses April to July.
snow_timeseries_temp_springsummer <- snow_timeseries_filtered %>%
  left_join(spring_summer_temp_QHI_interpolated, by = c("year" = "WINTER_YEAR"))

# Visualize using a RdBu palette with Red for warmer temperatures and blue for colder
ggplot(snow_timeseries_temp_springsummer, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
  geom_point() +
  #geom_smooth(se=FALSE, size = 0.5, aes(group = year)) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Mean Spring-Summer Temperatures (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 220)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse")


## ANALYSIS 1: How do snowmelt traits relate to yearly and seasonal temperatures?

# Calculate: predicted first meltout date, predicted 50% meltout date, predicted 90% meltout date, and predicted last snow cover date.




## ANALYSIS 2: How does greenup, peak NDVI, and senescence date relate to meltout date for a pixel?



## ANALYSIS 3: How is average meltout date spatially patterned across the landscape?
