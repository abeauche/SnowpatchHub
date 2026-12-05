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

# Per-year logistic melt curve:  cover(doy) = U / (1 + exp(k * (doy - m)))
# U = peak observed cover that year, m = midpoint (50% of U), k = melt steepness.
# Event dates come from solving the fitted curve, then are clamped to the bracket
# between the two scenes that straddle the threshold, so a curve can never
# contradict what was actually observed.
# Uses snow_timeseries_filtered (date, snow_cover_percent, valid_pixel_count, year, doy)

# ---- Settings ---------------------------------------------------------------
thr_first  <- 99
thr_50     <- 50
thr_90     <- 10
thr_last   <- 0.05
persist    <- FALSE
min_valid  <- 0.9
min_scenes <- 3
min_fit    <- 5      # minimum scenes to attempt a curve fit (else linear fallback)

df <- snow_timeseries_combined %>%
  filter(doy < 280, !is.na(snow_cover_percent), !is.na(subsite)) %>%
  group_by(subsite) %>%
  filter(valid_pixel_count / max(valid_pixel_count) >= min_valid) %>%
  ungroup()

# ---- Bracket from observations (same as before) ------------------------------
cross_date <- function(d, f, thr, persist = FALSE) {
  n <- length(f)
  above <- f >= thr
  if (persist) {
    i <- if (any(above)) max(which(above)) else 0
  } else {
    below <- which(!above)
    i <- if (length(below)) min(below) - 1 else n
  }
  if (i == 0) return(c(doy = NA, lo = NA, hi = NA, flag = "before"))
  if (i == n) return(c(doy = NA, lo = NA, hi = NA, flag = "after"))
  est <- d[i] + (f[i] - thr) / (f[i] - f[i + 1]) * (d[i + 1] - d[i])
  c(doy = est, lo = d[i], hi = d[i + 1], flag = "ok")
}

# ---- Logistic fit ------------------------------------------------------------
fit_curve <- function(d, f) {
  if (length(d) < min_fit) return(NULL)
  U <- max(f)
  if (U <= 0) return(NULL)
  m0 <- suppressWarnings(approx(f, d, xout = U / 2, ties = mean)$y)
  if (is.na(m0)) m0 <- median(d)
  dat <- data.frame(d = d, f = f)
  fit <- try(nls(f ~ U / (1 + exp(k * (d - m))), data = dat,
                 start = list(m = m0, k = 0.1), algorithm = "port",
                 lower = c(m = min(d), k = 0.001), upper = c(m = max(d), k = 5)),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  list(m = coef(fit)[["m"]], k = coef(fit)[["k"]], U = U)
}

# doy at which the fitted curve equals thr
curve_date <- function(cf, thr) {
  if (is.null(cf) || thr >= cf$U) return(NA_real_)
  cf$m + log(cf$U / thr - 1) / cf$k
}

# ---- One event: observed bracket + curve estimate clamped inside it -----------
event_est <- function(d, f, cf, thr, persist) {
  b <- cross_date(d, f, thr, persist)
  if (b[["flag"]] != "ok") return(b)
  lo <- as.numeric(b[["lo"]]); hi <- as.numeric(b[["hi"]])
  est <- curve_date(cf, thr)
  est <- if (is.na(est)) as.numeric(b[["doy"]]) else min(max(est, lo), hi)  # fallback: linear
  c(doy = est, lo = lo, hi = hi, flag = "ok")
}

year_events <- function(x) {
  x <- x[order(x$doy), ]
  d <- x$doy; f <- x$snow_cover_percent
  cf <- fit_curve(d, f)
  e1 <- event_est(d, f, cf, thr_first, FALSE)
  e5 <- event_est(d, f, cf, thr_50, persist)
  e9 <- event_est(d, f, cf, thr_90, persist)
  e0 <- event_est(d, f, cf, thr_last, persist)
  num <- function(e, nm) as.numeric(e[[nm]])
  data.frame(
    subsite = x$subsite[1], year = x$year[1], n_scenes = length(d), curve_fit = !is.null(cf),
    first_melt_doy = num(e1, "doy"), first_melt_lo = num(e1, "lo"),
    first_melt_hi = num(e1, "hi"), first_melt_flag = e1[["flag"]],
    melt50_doy = num(e5, "doy"), melt50_lo = num(e5, "lo"),
    melt50_hi = num(e5, "hi"), melt50_flag = e5[["flag"]],
    melt90_doy = num(e9, "doy"), melt90_lo = num(e9, "lo"),
    melt90_hi = num(e9, "hi"), melt90_flag = e9[["flag"]],
    last_snow_doy = num(e0, "doy"), last_snow_lo = num(e0, "lo"),
    last_snow_hi = num(e0, "hi"), last_snow_flag = e0[["flag"]],
    row.names = NULL
  )
}

groups <- split(df, list(df$subsite, df$year))
groups <- groups[vapply(groups, nrow, integer(1)) >= min_scenes]
events <- do.call(rbind, lapply(groups, year_events))
rownames(events) <- NULL

print(events)
write.csv(events, "snow_events_curve.csv", row.names = FALSE)


# Fix first melt based on imagery visible on copernicus browser (higher cloud cover so filtered out earlier)
manual <- data.frame(subsite = c("QHI1", "QHI3"), year = 2021,
                     lo = c(103, 104), hi = c(104, 108))

for (i in seq_len(nrow(manual))) {
  fix <- events$subsite == manual$subsite[i] & events$year == manual$year[i]
  events$first_melt_lo[fix]   <- manual$lo[i]
  events$first_melt_hi[fix]   <- manual$hi[i]
  events$first_melt_doy[fix]  <- (manual$lo[i] + manual$hi[i]) / 2
  events$first_melt_flag[fix] <- "manual"
}

# ---- Fitted curve per year ----------------------------------------------------
curves <- bind_rows(lapply(split(df, list(df$subsite, df$year), drop = TRUE), function(x) {
  x <- x[order(x$doy), ]
  cf <- fit_curve(x$doy, x$snow_cover_percent)
  if (is.null(cf)) return(NULL)
  grid <- seq(min(x$doy), max(x$doy), length.out = 200)
  data.frame(subsite = x$subsite[1], year = x$year[1], doy = grid,
             fitted = cf$U / (1 + exp(cf$k * (grid - cf$m))))
}))

# ---- Events in long format (predicted date + bracket + threshold height) ------
thr_tbl <- c(first_melt = thr_first, melt50 = thr_50, melt90 = thr_90, last_snow = thr_last)

ev_long <- events %>%
  select(subsite, year, matches("^(first_melt|melt50|melt90|last_snow)_(doy|lo|hi)$")) %>%
  pivot_longer(-c(subsite, year), names_to = c("event", ".value"),
               names_pattern = "^(.*)_(doy|lo|hi)$") %>%
  mutate(thr   = thr_tbl[event],
         event = factor(event, levels = names(thr_tbl),
                        labels = c("First melt", "50% melted", "90% melted", "Last snow")))

# ---- Plot ---------------------------------------------------------------------
# grey points/dashes = observed scenes (dashed line = linear interpolation between them)
# black line         = fitted logistic curve
# coloured dot       = predicted event date; bar = bracket from observed scenes
ggplot() +
  geom_line(data = df, aes(doy, snow_cover_percent),
            colour = "grey60", linetype = "dashed") +
  geom_point(data = df, aes(doy, snow_cover_percent), colour = "grey30") +
  geom_line(data = curves, aes(doy, fitted), linewidth = 0.8) +
  geom_segment(data = ev_long,
               aes(x = lo, xend = hi, y = thr, yend = thr, colour = event),
               linewidth = 2, alpha = 0.5, na.rm = TRUE) +
  geom_point(data = ev_long, aes(doy, thr, colour = event),
             size = 2.5, na.rm = TRUE) +
  facet_wrap(~year) +
  labs(x = "Day of year", y = "Snow cover (%)", colour = NULL) +
  theme_classic() +
  facet_grid(subsite ~ year) +
  theme(legend.position = "bottom") 


# Plot: one line per event, bars show the bracket between bounding scenes
ggplot(ev_long, aes(year, doy, colour = event, group = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, alpha = 0.5, na.rm = TRUE) +
  geom_line(na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  scale_x_continuous(breaks = unique(ev_long$year)) +
  labs(x = "Year", y = "Day of year", colour = NULL,
       title = "Snow melt events by year") +
  theme_classic() +
  facet_wrap(~subsite) +
  theme(legend.position = "bottom") 




# Joining snowmelt data with Spring/Summer temperature averages. I expect that the shape of this curve is most influenced by the temperatures in this period because Spring/Summer encompasses April to July.
events_temp <- ev_long %>%
  left_join(spring_summer_temp_QHI_interpolated, by = c("year" = "WINTER_YEAR"))

ggplot(events_temp, aes(x = mean_temperature, y = doy, colour = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4, na.rm = TRUE) +
  geom_point(na.rm = TRUE) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(
      paste(rr.label, p.value.label, sep = "*`,`~")
    )),
    parse = TRUE
  ) +
  geom_smooth(method = "lm", na.rm = TRUE)

events_temp <- events_temp %>% mutate(w = 1 / pmax(hi - lo, 1))

ggplot(events_temp, aes(x = mean_temperature, y = doy, colour = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4, na.rm = TRUE) +
  geom_point(na.rm = TRUE) +
  geom_smooth(aes(weight = w), method = "lm", na.rm = TRUE) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(weight = w,
        label = after_stat(
          paste(rr.label, p.value.label, sep = "*`,`~")
        )),
    parse = TRUE
  )




# Test using winter temps only

winter_temp <- seasonal_temp_QHI_interpolated %>%
  filter(SEASON == "Winter")

events_winter <- ev_long %>%
  left_join(winter_temp, by = c("year" = "WINTER_YEAR")) %>%
  filter(event %in% c("First melt", "50% melted"))

### THIS IS A GOOD FIGURE --> probably not correct to use the three subsites to test though, not independent replicates --> should average
ggplot(events_winter, aes(x = mean_temperature, y = doy, colour = event)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4, na.rm = TRUE) +
  geom_point(na.rm = TRUE, aes(shape = subsite)) +
  geom_smooth(method = "lm", na.rm = TRUE) +
  labs(
    x = "Mean Winter Temperature (°C)",
    y = "Date of Year of Event",
    colour = "Event"
  ) + 
  stat_poly_eq(
    formula = y ~ x,
    aes(label = after_stat(
      paste(rr.label, p.value.label, sep = "*`,`~")
    )),
    parse = TRUE
  ) +
  theme_classic() +
  facet_wrap(~subsite)




# Duration between two events, with the shortest/longest possible duration from the brackets
dur_fun <- function(ev, from, to, label) {
  data.frame(
    year     = ev$year,
    type     = label,
    duration = ev[[paste0(to, "_doy")]] - ev[[paste0(from, "_doy")]],
    lo       = ev[[paste0(to, "_lo")]]  - ev[[paste0(from, "_hi")]],   # shortest possible
    hi       = ev[[paste0(to, "_hi")]]  - ev[[paste0(from, "_lo")]]    # longest possible
  )
}

dur <- bind_rows(
  dur_fun(events, "first_melt", "last_snow", "First melt to last snow"),
  dur_fun(events, "first_melt", "melt90",    "First melt to 90% melted"),
  dur_fun(events, "melt50",     "melt90",    "50% to 90% melted")
) %>%
  left_join(yearly_temp_QHI_interpolated, by = c("year" = "WINTER_YEAR")) %>%
  filter(!is.na(duration), !is.na(mean_temperature)) %>%
  mutate(w = 1 / pmax(hi - lo, 1))      # down-weight years with wide brackets

# ---- Plot ---------------------------------------------------------------------
ggplot(dur, aes(mean_temperature, duration)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4) +
  geom_point() +
  geom_smooth(aes(weight = w), method = "lm") +
  facet_wrap(~type, scales = "free_y") + 
  stat_poly_eq(
    formula = y ~ x,
    aes(weight = w,
        label = after_stat(
          paste(rr.label, p.value.label, sep = "*`,`~")
        )),
    parse = TRUE,
    label.x = "right",
    label.y = "top"
  ) +
  labs(x = "Yearly mean temperature (°C)", y = "Duration (days)") +
  theme_classic()

# ---- Slopes (weighted) --------------------------------------------------------
dur %>%
  group_by(type) %>%
  group_modify(~ tidy(lm(duration ~ mean_temperature, data = .x, weights = w))) %>%
  filter(term == "mean_temperature") %>%
  select(type, estimate, std.error, p.value)





# Mapping tests:

library(terra)

