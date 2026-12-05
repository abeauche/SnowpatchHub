# ====================================================
# Script Name: SnowpatchAnalysis_AB.R
# Course: FRST_V 538 2026W T1
# Author: Alexandre Beauchemin
# Date Created: 2026-11-20
# Last Modified: 2026-12-04
# Description: This script first uses the Sentinel Hub API to export Sentinel-2 L2A 
# imagery and calculate NDSI values for selected AOIs on Qikiqtaruk-Herschel Island 
# from April 2016 to October 2026. Separately, it also aggregates data from local 
# ECCC meteorological stations and interpolates missing data for the site. It then 
# combines both datasets and calculates key site-level snowmelt events (First snowmelt,
# 50% snowmelt, 90% snowmelt, and last snow cover). Last, it fits linear models 
# relating seasonal temperatures to these events.
# Dependencies: AOI_coordinates_AB.geojson, ECCC_climate_data_QHI/climate-daily.csv, ECCC_climate_data_inuvik/climate-daily.csv. Packages: tidyverse, CDSE, sf, terra, rsi, ggpmisc, broom.
# Output files: snow_timeseries_combined.csv, daily_temp_QHI_interpolated.csv, seasonal_temp_QHI_interpolated.csv, yearly_temp_QHI_interpolated.csv, QHI_snowmelt_dates.csv
# ====================================================


#### SETUP ----

# Load libraries
library(tidyverse)
library(CDSE)
library(sf)
library(terra)
library(rsi)
library(ggpmisc)
library(broom)

# Set working directory
setwd("/Users/alexandrebeauchemin/SnowpatchHub")


#### PART 1: SENTINEL 2 DATA EXPORT (Shared with "QHI_SMOD_mapping_AB.R" script) ----

## Access the Sentinel Hub API from the Copernicus Data Space Ecosystem (CDSE) to export Sentinel 2 imagery

# Authenticate using CDSE OAuth credentials obtained from CDSE dashboard
token <- GetOAuthToken(
  id = "sh-aef9e62b-0bbf-40f8-bc2d-5cdbbbeb8915",
  secret = "MXJ8GvxMRUlCwOJoDluylg3vmNw8XPVTG0vMsIzODwkyb8CRwKg9qy47QooRS7zccmE1b6sYRXsNntYMljgpeK"
)

# Define AOIs (Areas of Interest) using .geojson file exported from QGIS
aoi <- st_read("data/AOI_files/AOI_coordinates_AB.geojson")

# Filter for one AOI at a time (repeat for each individual AOI, editing file paths)
aoi <- aoi %>% filter(id==1)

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
  filter(month %in% c(3:10)) # We selected months from March to October based on the average snowfree period in the region. March 2016 did not have a scene with cloud cover <10
dates <- as.Date(clean_scenes$acquisitionDate)

# Obtain NDSI index from rsi package (Required for Sentinel Hub API)
ndsi_index <- rsi::spectral_indices() %>%
  filter(short_name == "NDSI") # The x argument in the MakeEvalScript() function below requires the short_name of a spectral index of rsi::spectral_indices()

# Generate a Sentinel Hub API evaluation script, and combine into a character string
evalscript <- MakeEvalScript( # This function generates a JavaScript used for calculating a spectral index using the imagery specified in the constellation argument
  x = ndsi_index, 
  constellation = "sentinel-2"
)
evalscript_string <- paste(evalscript, collapse = "\n") # The script argument of the GetIMage() function requires a character string of length one. Alternatively, the previous output could have been saved as a separate file and directly read into the function.

# Loop through each date and use GetImage() to download a cropped GeoTIFF
for (d in as.character(dates)) {
  
  out_file <- file.path( # Assign path and determine naming structure for output files
    "data/sentinel_imagery_QHI1_10", # Edit according to which AOI is being used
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


#### PART 2: SENTINEL 2 DATA PREPARATION & QUALITY CONTROL ----

# Create a list of files
files <- list.files(
  "data/sentinel_imagery_QHI1_10", # Again, edit according to which AOI is being used
  pattern = "\\.tif$",
  full.names = TRUE
)

# Sanity check: Read in one file to confirm GetImage() function worked well. In parallel, these can also be imported into QGIS and visually inspected there.
test_raster <- rast(files[1])

test_raster # Summary information for raster
nlyr(test_raster) # Number of layers should be 1 (NDSI output calculated directly)
cellSize(test_raster, unit = "m") # Pixel size is 396.807594 sq m, or 0.000397 sq km.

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
  "2026-06-20", # for QHI1,2
  "2026-08-05", # only for QHI3
  "2024-06-11", # for all three
  "2019-07-12", # for QHI3
  "2020-04-12", # for QHI3
  "2022-06-08"#, # all three
  # "2018-09-26" # Early season snowfall, filtered out later
)))

# Save file as csv, add site information
snow_timeseries_filtered_QHI1 <- snow_timeseries_filtered %>%
  mutate(site = "QHI") %>%
  mutate(subsite = "QHI1")
# write_csv(snow_timeseries_filtered_QHI1, "outputs/snow_timeseries_filtered_QHI1.csv")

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

# Join all subsite datasets together
snow_timeseries_filtered_QHI1 <- read_csv("outputs/snow_timeseries_filtered_QHI1.csv")
snow_timeseries_filtered_QHI2 <- read_csv("outputs/snow_timeseries_filtered_QHI2.csv")
snow_timeseries_filtered_QHI3 <- read_csv("outputs/snow_timeseries_filtered_QHI3.csv")
snow_timeseries_combined <- bind_rows(list(snow_timeseries_filtered_QHI1, snow_timeseries_filtered_QHI2, snow_timeseries_filtered_QHI3))
# write_csv(snow_timeseries_combined, "outputs/snow_timeseries_combined.csv")


#### PART 3: ECCC CLIMATE DATA PREPARATION & INTERPOLATION ----

## HERSCHEL ISLAND Meteorological Station (ECCC)

# Read downloaded file
QHI <- read_csv("data/ECCC_climate_data_QHI/climate-daily.csv")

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
inuvik <- read_csv("data/ECCC_climate_data_inuvik/climate-daily.csv")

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

# Assign levels to SEASON to ensure correct ordering
temp_comparison <- temp_comparison %>%
  mutate(
    SEASON = factor(
      SEASON,
      levels = c("Winter", "Spring", "Summer", "Autumn")
    )
  )

# Quick visualization using ggplot and geom_smooth(method = "lm", about the same outputs)
(temp_interpolation_plot <- ggplot(temp_comparison, aes(x = MEAN_TEMPERATURE_Inuvik, y = MEAN_TEMPERATURE_QHI, colour = as.factor(SEASON))) +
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
  scale_colour_manual(
    values = c(
      "Winter" = "#4776A8",
      "Spring" = "#79A995",
      "Summer" = "#C65D55",
      "Autumn" = "#C18A55"
    )
  ) +
  labs(
    x = "Daily mean temperature (Inuvik) (°C)",
    y = "Daily mean temperature (Herschel Island) (°C)",
    colour = "Season") +
  theme_classic()
)

# Save output
# ggsave("outputs/temp_interpolation_plot.png", plot = temp_interpolation_plot)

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
seasonal_temp_QHI_interpolated <- daily_temp_QHI_interpolated %>%
  group_by(WINTER_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE_QHI_FILLED, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE_QHI_FILLED)),
    .groups = "drop"
  )

# Aggregate by year
yearly_temp_QHI_interpolated <- daily_temp_QHI_interpolated %>%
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

# Save files as csv
# write_csv(daily_temp_QHI_interpolated, "outputs/daily_temp_QHI_interpolated.csv")
# write_csv(seasonal_temp_QHI_interpolated, "outputs/seasonal_temp_QHI_interpolated.csv")
# write_csv(yearly_temp_QHI_interpolated, "outputs/yearly_temp_QHI_interpolated.csv")

# Quick visualization for sanity check
ggplot(seasonal_temp_QHI_interpolated, aes(x = WINTER_YEAR, y = mean_temperature, colour = as.factor(SEASON))) +
  geom_point() +
  theme_classic()


#### PART 4: DATA ANALYSIS & VISUALIZATION ----

## PRELIMINARY EXPLORATION: Visualizing snowmelt patterns in relation to seasonal temperatures temperatures

# Joining snowmelt data with seasonal temperature averages. I hypothesize that snowmelt trajectories are most influenced by the temperatures in Spring/Summer because this period encompasses April to July, when most snowmelt is happening.
# pivot_wide() seasonal dataset to allow for merging with snowmelt data
seasonal_temp_QHI_wide <- seasonal_temp_QHI_interpolated %>%
  filter(WINTER_YEAR != 2027) %>% # Filter out October and November of 2026
  select(WINTER_YEAR, SEASON, mean_temperature) %>% # Pivot wider
  pivot_wider(
    names_from = SEASON,
    values_from = mean_temperature
  )

# Join climate with snowmelt data, averaging snow cover data across all three subsites
snow_timeseries_seasonal <- snow_timeseries_combined %>%
  left_join(seasonal_temp_QHI_wide, by = c("year" = "WINTER_YEAR")) %>%
  group_by(date, Winter, Spring, Summer, Autumn, doy, year) %>%
  summarize(mean_snow_pixel = mean(snow_pixel_count),
            mean_valid_pixel = mean(valid_pixel_count),
            mean_snow_percent = mean(snow_cover_percent),
            .groups = "drop")

# Joining snowmelt data with yearly temperature averages, and calculate average April:July temperatures
snow_timeseries_seasonal <- snow_timeseries_seasonal %>%
  left_join(yearly_temp_QHI_interpolated, by = c("year" = "WINTER_YEAR")) %>%
  mutate(SpringSummer = (Spring + Summer)/2)

# Quick visualization: Visualize using a RdBu palette with Red for warmer temperatures and blue for colder
ggplot(snow_timeseries_seasonal, aes(x = doy, y = mean_snow_percent, colour = mean_temperature)) +
  geom_point() +
  #geom_smooth(se=FALSE, size = 0.5, aes(group = year)) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Mean snow-covered area (%)",
    colour = "Yearly mean temperature (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 250)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse") 


## MAIN ANALYSIS: How do seasonal snowmelt traits relate to yearly and seasonal temperatures?

## Calculate predicted first meltout date, predicted 50% meltout date, predicted 90% meltout date, and predicted last snow cover date.

# Defining event thresholds as snow-cover fraction of the area and function parameters
thr_first <- 95 # First date below 95% snow cover (2021 starts time series at 96%)
thr_50 <- 50  # 50% melted: first date below 50% snow cover
thr_90 <- 10  # 90% melted: first date below 10% snow cover
thr_last <- 0.8 # Last snow: first date below 0.8% (adjusted to force a last date for each year, otherwise 2022 and 2026 never cross threshold)
min_scenes <- 10 # Require a minimum of 10 scenes per year to calculate these events
persist <- FALSE # persist <- FALSE indicates that the 50%/90%/last snow dates are calculated from the first time cover dropped below threshold, rather than from the last time above threshold (TRUE) which could be impacted by late season snow.

# Define cross_date() function to estimate the date when snow cover crosses below a given threshold, linearly interpolated between scenes. True date lies between it and the next scene.
# Additionally, for troubleshooting, flag "ok" (threshold is crossed between available scenes), "before" (snow cover already below threshold at first scene), "after" (snow cover never dropped below threshold)
cross_date <- function(d, f, thr, persist = FALSE) {
  n <- length(f)
  above <- f >= thr
  if (persist) {
    i <- if (any(above)) max(which(above)) else 0
  } else {
    below <- which(!above)
    i <- if (length(below)) min(below) - 1 else n
  }
  if (i == 0) return(c(doy = NA, lo = NA, hi = NA, flag = "before")) # Flag if threshold is alread crossed at first observation
  if (i == n) return(c(doy = NA, lo = NA, hi = NA, flag = "after")) # Flag if threshold is not yet crossed at final observation
  est <- d[i] + (f[i] - thr) / (f[i] - f[i + 1]) * (d[i + 1] - d[i]) # Estimate date threshold is crossed using linear interpolation
  c(doy = est, lo = d[i], hi = d[i + 1], flag = "ok") # Return estimated date threshold has been crossed, last date before threshold was crossed, next date, and "ok" flag
}

# Define year_events() function to calculate event dates for each year in time series
year_events <- function(x) {
  x <- x[order(x$doy), ]
  d <- x$doy
  f <- x$mean_snow_percent
  e1 <- cross_date(d, f, thr_first, persist = persist) # Apply cross_date() to identify first melt event
  e5 <- cross_date(d, f, thr_50, persist = persist) # Apply cross_date() to identify 50% melt event
  e9 <- cross_date(d, f, thr_90, persist = persist) # Apply cross_date() to identify 90% melt event
  e0 <- cross_date(d, f, thr_last, persist = persist) # Apply cross_date() to identify last melt event
  
  data.frame( # Output dataframe with all above outputs appropriately labelled
    year = x$year[1],
    n_scenes = length(d),
    first_melt_doy = as.numeric(e1["doy"]), first_melt_lo  = as.numeric(e1["lo"]),
    first_melt_hi  = as.numeric(e1["hi"]), first_melt_flag = e1["flag"],
    melt50_doy = as.numeric(e5["doy"]), melt50_lo  = as.numeric(e5["lo"]),
    melt50_hi  = as.numeric(e5["hi"]), melt50_flag = e5["flag"],
    melt90_doy = as.numeric(e9["doy"]), melt90_lo  = as.numeric(e9["lo"]),
    melt90_hi  = as.numeric(e9["hi"]), melt90_flag = e9["flag"],
    last_snow_doy = as.numeric(e0["doy"]), last_snow_lo  = as.numeric(e0["lo"]),
    last_snow_hi  = as.numeric(e0["hi"]), last_snow_flag = e0["flag"],
    row.names = NULL
  )
}

# Apply function every year in dataset sequentially, bind all outputs together
groups <- split(snow_timeseries_seasonal, snow_timeseries_seasonal$year, drop = TRUE)
groups <- groups[vapply(groups, nrow, integer(1)) >= min_scenes] # Filter for only years with more than 10 scenes
events <- do.call(rbind, lapply(groups, year_events))
rownames(events) <- NULL

# pivot_longer() and rename columns
events_long <- events %>%
  select(year, matches("^(first_melt|melt50|melt90|last_snow)_(doy|lo|hi)$")) %>%
  pivot_longer(-year,
               names_to = c("event", ".value"),
               names_pattern = "^(.*)_(doy|lo|hi)$") %>%
  mutate(event = factor(event,
                        levels = c("first_melt", "melt50", "melt90", "last_snow"),
                        labels = c("First melt (<95%)", "50% melted",
                                   "90% melted", "Last snow")))

# Quick visualization for sanity check: plotting each event, error bars show the bracket between bounding scenes
(events_doy_plot <- ggplot(events_long, aes(year, doy, colour = event, group = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, alpha = 0.5, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  scale_x_continuous(breaks = unique(events_long$year)) +
  labs(x = "Year", y = "Day of year (DOY)", colour = NULL) +
  theme_classic() +
  theme(legend.position = "bottom") 
)

# Save output
# ggsave("outputs/events_doy_plot.png", plot = events_doy_plot)

# Combine events dataset with seasonal and yearly temperatures 
events_temp <- events_long %>%
  left_join(seasonal_temp_QHI_wide, by = c("year" = "WINTER_YEAR")) %>%
  left_join(yearly_temp_QHI_interpolated, by = c("year" = "WINTER_YEAR")) %>%
  mutate(SpringSummer = (Spring + Summer)/2) 

# Save as csv file
# write_csv(events_temp, "outputs/QHI_snowmelt_dates.csv")

# Select early-season events to model relationship with mean winter temperature
events_temp_winter <- events_temp %>%
  filter(event %in% c("First melt (<95%)", "50% melted")) 

# Fit and plot linear models relating doy of each event to mean winter temperature
(winter_first_50_melt_plot <- ggplot(events_temp_winter, aes(x = Winter, y = doy, colour = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4, na.rm = TRUE) +
  geom_point(na.rm = TRUE) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(
      paste(eq.label, rr.label, p.value.label, sep = "*`,`~")
    )),
    parse = TRUE
  ) +
  labs(
    x = "Mean winter temperature (°C)",
    y = "Day of year (DOY)",
    colour = "Snow event"
  ) +
  geom_smooth(method = "lm", na.rm = TRUE) +
  theme_classic()
)

# Save output
# ggsave("outputs/winter_first_50_melt_plot.png", plot = winter_first_50_melt_plot)

# Select mid- to late-season events to model relationship with mean spring and summer temperature
events_temp_SpringSummer <- events_temp %>%
  filter(event %in% c("50% melted", "90% melted", "Last snow")) 

# Fit and plot linear models relating doy of each event to mean April-July temperature
(spring_summer_50_90_last_melt_plot <- ggplot(events_temp_SpringSummer, aes(x = SpringSummer, y = doy, colour = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4, na.rm = TRUE) +
  geom_point(na.rm = TRUE) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(
      paste(eq.label, rr.label, p.value.label, sep = "*`,`~")
    )),
    parse = TRUE
  ) +
  labs(
    x = "Mean April-July temperature (°C)",
    y = "Day of year (DOY)",
    colour = "Snow event"
  ) +
  geom_smooth(method = "lm", na.rm = TRUE) +
  theme_classic()
)

# Save output
# ggsave("outputs/spring_summer_50_90_last_melt_plot.png", plot = spring_summer_50_90_last_melt_plot)
