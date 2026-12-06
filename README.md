# SnowpatchHub
Repository containing scripts and data for Alexandre Beauchemin and Samantha Solis de Ovando's FRST_V538 final project analysis, developed in November 2026.

The scripts/ folder contains three main scripts:
- **QHI_SMOD_mapping_AB.R**: Script used to extract and process whole-island Sentinel-2 L2A imagery and estimate average 2016-2026 SMOD for each pixel (RQ1).
- **SnowpatchAnalysis_AB.R**: Script used to extract and process subsite-specific Sentinel-2 L2A imagery and estimate seasonal snowmelt dates for every year, and analyze them in relation to local climate (RQ2).
- **NDVI_Snowpatch_SSDO.R**: Script is used to conduct a spatial correlation analysis relating pixel NDVI to distance from snowpatch edge (RQ3) and NDVI to snowpatch size (RQ4). 

**Summary of findings**
Our study indicated that (1) the average 2016-2026 snow melt-out date (SMOD) varied largely across Qikiqtaruk, with the earliest pixels becoming snow-free more than four months earlier than the latest pixels, and some areas retaining snow until the next autumn’s first snowfall in up to 9 of 11 years included in the study (2) that early-season snowmelt trajectories were correlated with mean winter temperatures, with warmer winters linked to later first snowmelt on the landscape, and that conversely, the impact of summer temperatures on snow retention and melt-out was less consistent, (3) that pixel greenness (NDVI) was positively correlated with distance from snow edge up to a plateau beyond 40 metres from snow edge, and (4) that pixel greenness generally increased with snowpatch size, across all distances from the snow edge. 

<img width="715" height="402" alt="image" src="https://github.com/abeauche/SnowpatchHub/blob/main/outputs/meltout_analysis_QHI_simple_AB_ppt.png" />

**Figure 1.** Average snow melt-out date (SMOD) across Qikiqtaruk between 2016-2026 varied greatly by location, with the earliest locations experiencing melt-out by early April and the latest sites experiencing melt-out in August.

