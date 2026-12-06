# ====================================================
# Script Name: NDVI_snowpatch_SSDO.R
# Course: FRST_V 538 2026W T1
# Author: Samantha Solis de Ovando
# Description: This script is used to conduct a spatial correlation analysis, and 
# is used to clean data and calculate mean values per distance band, and visualize 
# NDVI by distance bands, as well as NDVI by snowpatch size. This script is also 
# used for a linear mixed-effects model, using distance buffer, snowpatch area, 
# and distance x year as fixed effects, and snowpatch identity as the random effect, 
# visualize model predictions, and conduct Type III anova and post-hoc tests.
# Dependencies: 2023_new_10mNDVI.csv, 2026_bufferring_NDVI.csv. Packages: tidyverse, lmerTest, emmeans, patchwork
# ====================================================

# Load libraries
library(tidyverse)
library(lmerTest)
library(emmeans)
library(patchwork)

# Set working directory
setwd("/Users/alexandrebeauchemin/SnowpatchHub")

# Load data
ndvi_data_2023 <- read_csv("data/2023_new_10mNDVI.csv")
ndvi_data_2026 <- read_csv("data/2026_bufferring_NDVI.csv")

#Remove snow pixels, water, other non-veg + remove small snow patches
#removing NDVI values associated with snowpatches smaller than 1200m2, due to spatial resolution of NDSI layer (B11=20m resolution)
ndvi_data_2023_clean <- ndvi_data_2023 %>% filter(NDVI >= 0.0, area_snowpatch_m2 >= 1200)
ndvi_data_2026_clean <- ndvi_data_2026 %>% filter(NDVI >= 0.0, area_snowpatch_m2 >= 1200)

# Boxplot, NDVI by distance from snowpatch
boxplot(NDVI ~ distance,
  data = ndvi_data_2023_clean, 
  xlab = "Distance from snow edge (m)", 
  ylab = "NDVI", 
  col = "#8cd88c")

boxplot(NDVI ~ distance,
  data = ndvi_data_2026_clean, 
  xlab = "Distance from snow patch (m)", 
  ylab = "NDVI", 
  col = "#8cd88c")

# Calculate mean NDVI by distance buffer per patch
mean_ndvi_2023 <- ndvi_data_2023_clean %>% group_by(patch_id, distance, area_snowpatch_m2) %>% 
  summarize(mean_ndvi = mean(NDVI, na.rm = TRUE)) %>%
  ungroup()

mean_ndvi_2026 <- ndvi_data_2026_clean %>% group_by(patch_id, distance, area_snowpatch_m2) %>% 
  summarize(mean_ndvi = mean(NDVI, na.rm = TRUE)) %>%
  ungroup()

# Scatterplot, mean NDVI by snowpatch area
ggplot(mean_ndvi_2023, aes(x = area_snowpatch_m2, y = mean_ndvi)) +
  geom_point(color = "#3D5168") +
  geom_smooth(method = "lm") + 
  labs(x = "Snow patch area (m²)", y = "Mean NDVI per 10m distance buffer", title = "2023") +
  theme_minimal()

ggplot(mean_ndvi_2026, aes(x = area_snowpatch_m2, y = mean_ndvi)) +
  geom_point(color = "#3D5168") +
  geom_smooth(method = "lm") + 
  labs(x = "Snow patch area (m²)", y = "Mean NDVI per 10m buffer", title = "2026") +
  theme_minimal()

# Faceted scatterplots, mean NDVI by distance buffer and snowpatch area
ggplot(mean_ndvi_2023, aes(x = area_snowpatch_m2, y = mean_ndvi)) +
  geom_point(color = "#3D5168") +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~ distance) +
  labs(x = "Snow patch area (m²)", y = "Mean NDVI", title = "2023") +
  theme_minimal()

ggplot(mean_ndvi_2026, aes(x = area_snowpatch_m2, y = mean_ndvi)) +
  geom_point(color = "#3D5168") +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~ distance) +
  labs(x = "Snow patch area (m²)", y = "Mean NDVI", title = "2026") +
  theme_minimal()


#### STATS ####
# RQ3: NDVI by distance from snow edge?

#Using a linear mixed-effects model to account for buffers being grouped by snowpatch
ndvi_combined <- bind_rows(
  mean_ndvi_2023 %>% mutate(year = "2023"),
  mean_ndvi_2026 %>% mutate(year = "2026")) %>%
  mutate(year = factor(year),
    snowpatch_unique_id = interaction(year, patch_id))

ndvi_combined <- ndvi_combined %>% mutate(distance_factor = factor(distance))

## mixed-effect model
model_10mbuffer <- lmer(mean_ndvi ~ distance_factor * year + area_snowpatch_m2 + (1 | snowpatch_unique_id),
  data = ndvi_combined)

predictions <- as.data.frame(
  emmeans(model_10mbuffer, ~ distance_factor * year)
) %>% mutate(distance = as.numeric(as.character(distance_factor)))

# model summary
summary(model_10mbuffer)
anova(model_10mbuffer, type = 3)

# coefficients 
fixef(model_10mbuffer)

# NDVI at each distance between years
comparisons <- contrast(emmeans(model_10mbuffer, ~ year | distance_factor),
  method = "revpairwise")

summary(comparisons, by = NULL, adjust = "holm")

## predicted NDVI values by snowpatchc area using the mixed-effects model
area_predictions <- as.data.frame(emmeans(model_10mbuffer, ~ area_snowpatch_m2,
    at = list(area_snowpatch_m2 = seq(
      min(ndvi_combined$area_snowpatch_m2),
      max(ndvi_combined$area_snowpatch_m2),
      length.out = 100))))

## Figure for paper
plotA <- ggplot(predictions, aes(x = distance, y = emmean, color = year, group = year)) +
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL),
    fill = "grey70",
    color = NA,
    alpha = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_color_manual(
    values = c("2023" = "#C87952",
               "2026" = "#428D9A"))+
  labs(x = "Distance from snowpatch edge (m)", y = "mean NDVI",
    color = "Year") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "right")

plotA

# predicted NDVI by snowpatch area plot
plotB <- ggplot(area_predictions, aes(x = area_snowpatch_m2, y = emmean)) +
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL),
    fill = "grey70", alpha = 0.4) +
  geom_line(color = "#588268", linewidth = 0.9) +
  labs(x = "Snowpatch area (m²)",
       y = "Mean NDVI") +
  theme_minimal()

plotB

#side by side panel plot for paper
combinedAB <- (plotA + plotB + plot_annotation(tag_levels = "A")) & theme(text = element_text(size = 14))

combinedAB
