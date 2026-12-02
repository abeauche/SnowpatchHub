# ====================================================
# Script Name: SnowpatchAnalysis_WIP_AB.R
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
library(ggplot2)
library(ggpmisc)
library(mgcv)
library(purrr)
library(minpack.lm)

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

# Transform AOIs to UTM Zone 7N
aoi_utm <- st_transform(aoi, 32607)

# Check CRS
st_crs(aoi_utm)


# Check CRS
st_crs(aoi)


# 3. Search the catalog for available scenes in your date range
scenes <- SearchCatalog(
  aoi = aoi_utm,
  from = "2016-05-01",
  to = "2026-09-30",
  collection = "sentinel-2-l2a",
  with_geometry = FALSE,
  token = token
)

# Filter by cloud cover (e.g., < 20%) and extract unique acquisition dates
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
    "/Users/alexandrebeauchemin/SnowpatchHub/sentinel_imagery_QHI1_10_utm",
    paste0("S2_L2A_", d, ".tif")
  )
  
  if (file.exists(out_file)) {
    file.remove(out_file)
  } # running into troubles with the function stopping if it detects a prexisting file
  
  GetImage(
    aoi = aoi_utm,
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

# Mask out cloudy pixels? Shadows?

# Avoid open water

# Delete 2026-06-20 (cloudy), 2024-06-11 figure out outliers --> early snowfall




#### ANALYSIS ----

files <- list.files(
  "/Users/alexandrebeauchemin/SnowpatchHub/sentinel_imagery_QHI1_10_utm",
  pattern = "\\.tif$",
  full.names = TRUE
)

test_raster <- rast(files[1])

test_raster
nlyr(test_raster)
names(test_raster)





# NDSI threshold for snow classification
ndsi_threshold <- 0.35 # determine what cutoff is most appropriate, cross reference with imagery --> 0.36 is the max value for 2026-08-05 which does have snow, 0.3 might be appropriate 

# Process each image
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
  
  # Total area with valid NDSI observations
  valid_area <- ifel(
    !is.na(ndsi),
    pixel_area,
    NA
  )
  
  total_valid <- global(
    valid_area, "sum", na.rm = TRUE
  )[1, 1]
  
  # Extract acquisition date from filename
  date <- as.Date(
    sub("^S2_L2A_(.*)\\.tif$", "\\1", basename(f))
  )
  
  data.frame(
    date = date,
    snow_area_km2 = total_snow,
    valid_area_km2 = total_valid,
    snow_cover_percent = 100 * total_snow / total_valid
  )
})

# Combine results
snow_timeseries <- bind_rows(snow_results) |>
  arrange(date)

head(snow_timeseries)


snow_timeseries <- snow_timeseries %>% mutate(
  year = lubridate::year(date),
  doy = lubridate::yday(date))

snow_timeseries_filtered <- snow_timeseries %>% filter(!date %in% as.Date(c(
  "2026-06-20",
  "2024-06-11",
  "2022-06-08",
  "2018-09-26"
)))



ggplot(snow_timeseries_filtered, aes(x = doy, y = snow_cover_percent, colour = as.factor(year))) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line() +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)"
  ) +
  theme_classic() +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 220))


?# Importing climate data
  
  # For Komakuk:
  komakuk <- read_csv("/Users/alexandrebeauchemin/SnowpatchHub/climate_data_komakuk/climate-daily.csv")

komakuk <- komakuk %>% mutate(
  MEAN_TEMPERATURE_QHI = MEAN_TEMPERATURE*0.97 + 0.75
) 

komakuk <- komakuk %>% mutate(
  WINTER_YEAR = if_else(LOCAL_MONTH >= 10, LOCAL_YEAR + 1, LOCAL_YEAR)
)

komakuk <- komakuk %>% mutate(SEASON = case_when(
  LOCAL_MONTH %in% c(10, 11, 12, 1, 2, 3) ~ "Winter",
  LOCAL_MONTH %in% c(4, 5) ~ "Spring",
  LOCAL_MONTH %in% c(6, 7) ~ "Summer",
  LOCAL_MONTH %in% c(8, 9) ~ "Autumn"
)
)

seasonal_temp_komakuk <- komakuk %>%
  group_by(LOCAL_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE_QHI, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE_QHI)),
    .groups = "drop"
  )

# QHI
QHI <- read_csv("/Users/alexandrebeauchemin/SnowpatchHub/climate_data_QHI/climate-daily.csv")

QHI <- QHI %>% mutate(
  WINTER_YEAR = if_else(LOCAL_MONTH >= 10, LOCAL_YEAR + 1, LOCAL_YEAR)
) %>% mutate(SEASON = case_when(
  LOCAL_MONTH %in% c(10, 11, 12, 1, 2, 3) ~ "Winter",
  LOCAL_MONTH %in% c(4, 5) ~ "Spring",
  LOCAL_MONTH %in% c(6, 7) ~ "Summer",
  LOCAL_MONTH %in% c(8, 9) ~ "Autumn"
)
)

seasonal_temp_QHI <- QHI %>%
  group_by(LOCAL_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE)),
    .groups = "drop"
  )


# Inuvik
inuvik <- read_csv("/Users/alexandrebeauchemin/SnowpatchHub/climate_data_inuvik/climate-daily.csv")

inuvik <- inuvik %>% mutate(
  WINTER_YEAR = if_else(LOCAL_MONTH >= 10, LOCAL_YEAR + 1, LOCAL_YEAR)
) %>% mutate(SEASON = case_when(
  LOCAL_MONTH %in% c(10, 11, 12, 1, 2, 3) ~ "Winter",
  LOCAL_MONTH %in% c(4, 5) ~ "Spring",
  LOCAL_MONTH %in% c(6, 7) ~ "Summer",
  LOCAL_MONTH %in% c(8, 9) ~ "Autumn"
)
)

seasonal_temp_inuvik <- inuvik %>%
  group_by(LOCAL_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE)),
    .groups = "drop"
  )


seasonal_temp_QHI <- seasonal_temp_QHI %>%
  mutate(mean_temperature_QHI = mean_temperature)

seasonal_temp_inuvik <- seasonal_temp_inuvik %>%
  mutate(mean_temperature_inuvik = mean_temperature)

seasonal_temp_comparison <- seasonal_temp_QHI %>%
  inner_join(
    seasonal_temp_inuvik,
    by = c("LOCAL_YEAR", "SEASON"),
    suffix = c("_QHI", "_Inuvik")
  )



ggplot(seasonal_temp_comparison, aes(x = mean_temperature_QHI, y = mean_temperature_Inuvik, colour = as.factor(SEASON))) +
  geom_point() +
  geom_smooth(method = lm, se=FALSE) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    colour = "black"
  ) +
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(rr.label)),
    parse = TRUE
  ) +
  theme_classic() 



temp_comparison <- QHI %>% select(
  "LOCAL_DATE", "LOCAL_YEAR", "LOCAL_MONTH", "LOCAL_DAY", "MEAN_TEMPERATURE", "SEASON"
) %>%
  inner_join(
    inuvik,
    by = c("LOCAL_DATE", "LOCAL_YEAR", "LOCAL_MONTH", "LOCAL_DAY", "SEASON"),
    suffix = c("_QHI", "_Inuvik")
  )

ggplot(temp_comparison, aes(x = MEAN_TEMPERATURE_QHI, y = MEAN_TEMPERATURE_Inuvik, colour = as.factor(SEASON))) +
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
    x = "Daily mean temperature (Herschel Island) (°C)",
    y = "Daily mean temperature (Inuvik) (°C)",
    colour = "Season") +
  theme_classic() 


models <- temp_comparison %>%
  group_by(SEASON) %>%
  group_map(~ lm(MEAN_TEMPERATURE_QHI ~ MEAN_TEMPERATURE_Inuvik,
                 data = .x),
            .keep = TRUE)

names(models) <- unique(temp_comparison$SEASON)


daily_temp_interpolated <- temp_comparison %>%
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

seasonal_temp_interpolated <- daily_temp_interpolated %>%
  group_by(WINTER_YEAR, SEASON) %>%
  summarise(
    mean_temperature = mean(MEAN_TEMPERATURE_QHI_FILLED, na.rm = TRUE),
    n = sum(!is.na(MEAN_TEMPERATURE_QHI_FILLED)),
    .groups = "drop"
  )


seasonal_temp_interpolated <- seasonal_temp_interpolated %>%
  filter(!WINTER_YEAR == 2027)


ggplot(seasonal_temp_interpolated, aes(x = WINTER_YEAR, y = mean_temperature, colour = as.factor(SEASON))) +
  geom_point() +
  theme_classic()

yearly_temp_interpolated <- seasonal_temp_interpolated %>%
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


spring_summer_temp_interpolated <- seasonal_temp_interpolated %>%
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

# Compute seasonal average temperatures

# Winter: Oct-March

# Spring: April-May

# Summer: June-July

# Autumn: August-September 



snow_timeseries_temp_year <- snow_timeseries_filtered %>%
  left_join(yearly_temp_interpolated, by = c("year" = "WINTER_YEAR"))


ggplot(snow_timeseries_temp_year, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Yearly mean temperature (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 220)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse")



snow_timeseries_temp_springsum <- snow_timeseries_filtered %>%
  left_join(spring_summer_temp_interpolated, by = c("year" = "WINTER_YEAR"))

ggplot(snow_timeseries_temp_springsum, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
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



spring_temp <- seasonal_temp_interpolated %>%
  filter(SEASON == "Spring")

snow_timeseries_temp_spring <- snow_timeseries_filtered %>%
  left_join(spring_temp, by = c("year" = "WINTER_YEAR"))

ggplot(snow_timeseries_temp_spring, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Mean Spring Temperatures (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 170)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse")


summer_temp <- seasonal_temp_interpolated %>%
  filter(SEASON == "Summer")

snow_timeseries_temp_summer <- snow_timeseries_filtered %>%
  left_join(summer_temp, by = c("year" = "WINTER_YEAR"))

ggplot(snow_timeseries_temp_summer, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Mean Summer Temperatures (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 220)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse")



winter_temp <- seasonal_temp_interpolated %>%
  filter(SEASON == "Winter")

snow_timeseries_temp_winter <- snow_timeseries_filtered %>%
  left_join(winter_temp, by = c("year" = "WINTER_YEAR"))

ggplot(snow_timeseries_temp_winter, aes(x = doy, y = snow_cover_percent, colour = mean_temperature)) +
  geom_point() +
  # geom_smooth(se=FALSE) +
  geom_line(aes(group = year)) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Mean Winter Temperatures (°C)"
  ) +
  theme_classic() +
  theme(legend.position = "top") +
  scale_y_continuous(limits = c(0, 100)) +  
  scale_x_continuous(limits = c(100, 170)) + 
  scale_colour_continuous(palette = "RdBu", trans = "reverse")


### Model building

library(mgcv)

snow_timeseries_filtered_no2016 <- snow_timeseries_filtered %>%
  filter(year != 2016)

snow_models <- snow_timeseries_filtered %>%
  group_by(year) %>%
  nest() %>%
  mutate(
    model = map(data, ~ gam(
      snow_cover_percent/100 ~
        s(doy, k = 4),
      family = quasibinomial(link = "logit"),
      data = .x,
      method = "REML"
    ))
  )


fit_snowmelt <- function(df) {
  
  df <- df %>%
    filter(
      !is.na(doy),
      !is.na(snow_cover_percent)
    ) %>%
    arrange(doy)
  
  t50_start <- df$doy[
    which.min(abs(df$snow_cover_percent - 50))
  ]
  
  nlsLM(
    snow_cover_percent ~
      100 / (1 + exp((doy - t50) / scale)),
    data = df,
    start = list(
      t50 = t50_start,
      scale = 5
    ),
    lower = c(
      t50 = min(df$doy) - 30,
      scale = 0.5
    ),
    upper = c(
      t50 = max(df$doy) + 30,
      scale = 30
    ),
    control = nls.lm.control(maxiter = 500)
  )
}


snow_models <- snow_timeseries_filtered %>%
  group_by(year) %>%
  nest() %>%
  mutate(
    model = map(data, fit_snowmelt)
  )

snowmelt_dates <- snow_models %>%
  mutate(
    t50 = map_dbl(model, ~ coef(.x)[["t50"]]),
    scale = map_dbl(model, ~ coef(.x)[["scale"]])
  ) %>%
  transmute(
    year,
    DOY_50_melt = t50,
    DOY_90_melt = t50 + scale * log(9),
    melt_duration = scale * log(9),
    maximum_melt_rate = 25 / scale
  )


snow_predictions <- snow_models %>%
  mutate(
    predictions = map2(data, model, ~ {
      newdata <- data.frame(
        doy = seq(100, 220, by = 0.25)
      )
      
      newdata$snow_cover_percent <- predict(
        .y,
        newdata = newdata
      )
      
      newdata
    })
  ) %>%
  select(year, predictions) %>%
  unnest(predictions)


ggplot() +
  geom_point(
    data = snow_timeseries_filtered,
    aes(x = doy, y = snow_cover_percent, colour = factor(year)),
    alpha = 0.4
  ) +
  geom_line(
    data = snow_predictions,
    aes(x = doy, y = snow_cover_percent,
        colour = factor(year)),
    linewidth = 1
  ) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Year"
  ) +
  theme_classic() +
  scale_y_continuous(limits = c(0, 100)) +
  scale_x_continuous(limits = c(100, 220))






library(scam)

snow_models_scam <- snow_timeseries_filtered %>%
  group_by(year) %>%
  nest() %>%
  mutate(
    model = map(data, ~ scam(
      snow_cover_percent ~
        s(doy, bs = "mpd", k = 5),
      data = .x
    ))
  )


snow_predictions <- snow_models_scam %>%
  mutate(
    predictions = map2(data, model, ~ {
      newdata <- data.frame(
        doy = seq(100, 220, by = 0.25)
      )
      
      newdata$snow_cover_percent <- predict(
        .y,
        newdata = newdata,
        type = "response"
      )
      
      newdata
    })
  ) %>%
  select(year, predictions) %>%
  unnest(predictions)

ggplot() +
  geom_point(
    data = snow_timeseries_filtered,
    aes(x = doy, y = snow_cover_percent, colour = factor(year)),
    alpha = 0.4
  ) +
  geom_line(
    data = snow_predictions,
    aes(x = doy, y = snow_cover_percent,
        colour = factor(year)),
    linewidth = 1
  ) +
  labs(
    x = "DOY",
    y = "Snow-covered area (%)",
    colour = "Year"
  ) +
  theme_classic() +
  scale_y_continuous(limits = c(0, 100)) +
  scale_x_continuous(limits = c(100, 220))



# Estimate key snowmelt traits

# MODEL SNOWMELT SHAPE



# MODEL SNOWMELT STATISTICS PER YEAR

# Combine in dataset with temperature statistics

# MODEL relationship




# Mapping tests:

library(terra)

# ---- Settings ---------------------------------------------------------------
ndsi_dir  <- "/Users/alexandrebeauchemin/SnowpatchHub/sentinel_imagery_QHI1_10_utm"            # folder with NDSI_YYYYMMDD.tif (single band)
years     <- 2016:2026
win_start <- "04-01"
win_end   <- "08-30"
ndsi_thr  <- 0.35               # test 0.3-0.4 for sensitivity
require2  <- TRUE              # ignore isolated snow detections
cell_m    <- 1000

# ---- Per-pixel melt-out logic -------------------------------------------------
# x: snow series (1/0/NA) in date order; doy: matching day-of-year
# returns: melt_doy, bracket_days, persists, no_snow_seen, n_valid
melt_fun <- function(x, doy, require2 = TRUE) {
  ok <- !is.na(x)
  n  <- sum(ok)
  if (n < 2) return(c(NA, NA, NA, NA, n))
  s <- x[ok]; d <- doy[ok]
  
  snow_idx <- which(s == 1)
  if (length(snow_idx) == 0) return(c(NA, NA, 0, 1, n))   # never snow
  
  if (require2) {
    confirmed <- snow_idx[vapply(snow_idx, function(i) {
      (i > 1 && s[i - 1] == 1) || (i < length(s) && s[i + 1] == 1)
    }, logical(1))]
    if (length(confirmed) > 0) snow_idx <- confirmed
  }
  
  last <- max(snow_idx)
  if (last == length(s)) return(c(NA, NA, 1, 0, n))       # snow at last scene
  
  lo <- d[last]; hi <- d[last + 1]
  c((lo + hi) / 2, hi - lo, 0, 0, n)
}

# ---- Process one year ---------------------------------------------------------
process_year <- function(yr) {
  files <- list.files(ndsi_dir, pattern = "^S2_L2A_\\d{4}-\\d{2}-\\d{2}\\.tif$", full.names = TRUE)
  dates <- as.Date(sub("^S2_L2A_(\\d{4}-\\d{2}-\\d{2})\\.tif$", "\\1", basename(files)), "%Y-%m-%d")
  keep  <- dates >= as.Date(paste0(yr, "-", win_start)) &
    dates <= as.Date(paste0(yr, "-", win_end))
  files <- files[keep]; dates <- dates[keep]
  o <- order(dates); files <- files[o]; dates <- dates[o]
  if (length(files) < 3) { warning("Too few scenes in ", yr); return(NULL) }
  
  ndsi <- rast(files)
  snow <- ifel(ndsi > ndsi_thr, 1, 0)       # NA stays NA
  doy  <- as.numeric(format(dates, "%j"))
  
  out <- app(snow, melt_fun, doy = doy, require2 = require2)
  names(out) <- c("melt_doy", "bracket_days", "persists", "no_snow_seen", "n_valid")
  out
}

res <- lapply(years, process_year)
names(res) <- years
res <- res[!vapply(res, is.null, logical(1))]

test <- process_year(2026)
writeRaster(test, "meltout_2026.tif", overwrite = TRUE)

for (yr in names(res)) writeRaster(res[[yr]], sprintf("meltout_%s.tif", yr), overwrite = TRUE)

# ---- Multi-year summaries -----------------------------------------------------
max_bracket <- 14
melt_stack <- rast(lapply(res, function(r) ifel(r$bracket_days <= max_bracket, r$melt_doy, NA)))
names(melt_stack) <- names(res)

melt_mean    <- mean(melt_stack, na.rm = TRUE)
melt_sd      <- stdev(melt_stack, na.rm = TRUE)
persist_freq <- mean(rast(lapply(res, function(r) r$persists)), na.rm = TRUE)

summary_r <- c(melt_mean, melt_sd, persist_freq)
names(summary_r) <- c("melt_mean", "melt_sd", "persist_freq")
writeRaster(summary_r, "meltout_summary.tif", overwrite = TRUE)

