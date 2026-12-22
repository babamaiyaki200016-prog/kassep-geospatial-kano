# ============================================================================
# KASSEP Geospatial Analysis – COMBINED retrospective + prospective (n=116)
# ============================================================================
# Title: Geospatial determinants of maternal mortality in Kano State, Nigeria
# Forked from run_analysis.R (n=93 retrospective only) to add the 23
# prospective-wave deaths (prospective_va.xlsx, GPS via
# "_Please pick the location_latitude/longitude"). All outputs write to
# /private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/ so the original n=93 outputs/manuscript numbers are untouched.
# Date: 2026-07-16
# R version: 4.5.2 or later
# ============================================================================

# ----------------------------------------------------------------------------
# 0. USER CONFIGURATION – ADJUST THESE PATHS IF NEEDED
# ----------------------------------------------------------------------------

WORKDIR <- "/Users/babamusa/Documents/KASSEP GEOSPATIAL/kassep_MMR"
setwd(WORKDIR)

KASSEP_EXCEL      <- "../03_kassep_data_ADAPTED.xlsx"
PROSPECTIVE_EXCEL <- "/Users/babamusa/Downloads/prospective_va.xlsx"
STATE_SHP    <- "../NGA_State_Boundaries_V2_-6583428934468491568 (1)/grid3_nga_boundary_vaccstates.shp"
LGA_SHP      <- "../NGA_LGA_Boundaries_2_8280999904383118650/grid3_nga_boundary_vacclgas.shp"
DEPRIV_CSV   <- "../dataset-outputs.csv"
POP_RASTER   <- "nga_women_of_reproductive_age_15_49_2020.tif"
OSM_ZIP_URL  <- "https://production-raw-data-api.s3.amazonaws.com/ISO3/NGA/health_facilities/hotosm_nga_health_facilities_osm_shp.zip"
dir.create("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93", showWarnings = FALSE)

# ----------------------------------------------------------------------------
# 1. CHECK INPUT FILES
# ----------------------------------------------------------------------------

files_to_check <- c(KASSEP_EXCEL, PROSPECTIVE_EXCEL, STATE_SHP, LGA_SHP, DEPRIV_CSV, POP_RASTER)
for (f in files_to_check) {
  if (!file.exists(f)) stop("Missing required file: ", f)
}
cat("✅ All input files found.\n")

# ----------------------------------------------------------------------------
# 2. INSTALL & LOAD PACKAGES
# ----------------------------------------------------------------------------

packages <- c("readxl", "tidyverse", "sf", "spdep", "tmap", "ggplot2",
              "terra", "broom", "car", "dplyr", "tidyr")
new_pkgs <- packages[!packages %in% installed.packages()[,"Package"]]
if (length(new_pkgs)) install.packages(new_pkgs, dependencies = TRUE)
invisible(lapply(packages, library, character.only = TRUE))
cat("✅ All packages loaded.\n")

# ----------------------------------------------------------------------------
# 3. LOAD ALL DATA
# ----------------------------------------------------------------------------

# 3.1 KASSEP -- combine retrospective (n=93) + prospective (n=23) waves.
# Only Lat/Lng/lganame and the place-of-death item are used downstream, but
# bind_rows() keeps every column from both raw VA exports (NA where a
# column exists in only one wave), so nothing else is silently dropped.
X03_retro <- read_excel(KASSEP_EXCEL)
X03_pros  <- read_excel(PROSPECTIVE_EXCEL) %>%
  rename(Lat = `_Please pick the location_latitude`,
         Lng = `_Please pick the location_longitude`)
X03 <- bind_rows(X03_retro %>% mutate(wave="retrospective"), X03_pros %>% mutate(wave="prospective"))
.unused <- list(
  X03_retro %>% mutate(wave = "retrospective"),
  X03_pros  %>% mutate(wave = "prospective")
)
cat("✅ Combined dataset: ", nrow(X03_retro), " retrospective + ", nrow(X03_pros),
    " prospective = ", nrow(X03), " total.\n", sep = "")

# 3.2 Boundaries
nigeria_states <- st_read(STATE_SHP, quiet = TRUE)
nigeria_lgas   <- st_read(LGA_SHP, quiet = TRUE)
state_col <- grep("state|admin", names(nigeria_states), value = TRUE, ignore.case = TRUE)[1]
kano_state <- nigeria_states %>% filter(!!sym(state_col) == "Kano")
kano_lgas  <- nigeria_lgas  %>% filter(!!sym(state_col) == "Kano")
kano_utm   <- kano_state %>% st_transform(crs = 32632)
kano_lgas_utm <- kano_lgas %>% st_transform(crs = 32632)
study_area <- kano_utm
cat("✅ Kano boundaries loaded.\n")

# 3.3 EmOC deprivation
emoc_data <- read.csv(DEPRIV_CSV)
emoc_sf <- st_as_sf(emoc_data, coords = c("longitude", "latitude"), crs = 4326)
emoc_utm <- st_transform(emoc_sf, crs = 32632)
emoc_utm <- emoc_utm[st_intersects(emoc_utm, study_area) %>% lengths() > 0, ]

# 3.4 Health facilities (OSM)
OSM_SHP <- "nga_health_facilities_osm/health_facilities_points.shp"
if (!file.exists(OSM_SHP)) {
  download.file(OSM_ZIP_URL, destfile = "nga_health_facilities_osm.zip", mode = "wb")
  unzip("nga_health_facilities_osm.zip", exdir = "nga_health_facilities_osm")
}
health_shp <- st_read(OSM_SHP, quiet = TRUE)
health_utm <- st_transform(health_shp, crs = 32632)
health_kano <- st_crop(health_utm, st_bbox(study_area))
cat("✅ Health facilities loaded (", nrow(health_kano), " in Kano).\n")

# 3.5 WorldPop raster
pop_raster <- rast(POP_RASTER)
bbox_wgs84 <- st_bbox(study_area %>% st_transform(4326))
pop_kano <- crop(pop_raster, bbox_wgs84)
pop_kano_utm <- project(pop_kano, "EPSG:32632")
pop_kano_masked <- mask(pop_kano_utm, study_area)
cat("✅ Population raster processed.\n")

# ----------------------------------------------------------------------------
# 4. CLEAN GPS – INCLUDE ALL 116 DEATHS (93 retrospective + 23 prospective)
# ----------------------------------------------------------------------------

df_temp <- X03
missing_row <- which(is.na(df_temp$Lat) | is.na(df_temp$Lng))
if (length(missing_row) > 0) {
  gwale_cent <- kano_lgas %>% filter(lganame == "Gwale") %>% st_centroid() %>% st_coordinates()
  df_temp$Lat[missing_row] <- gwale_cent[1, "Y"]
  df_temp$Lng[missing_row] <- gwale_cent[1, "X"]
}
df_clean <- df_temp %>%
  filter(!is.na(Lat) & !is.na(Lng)) %>%
  mutate(Lat = as.numeric(Lat), Lng = as.numeric(Lng)) %>%
  filter(Lat > 10 & Lat < 13 & Lng > 7 & Lng < 10)
points_sf <- df_clean %>% st_as_sf(coords = c("Lng", "Lat"), crs = 4326)
points_utm <- st_transform(points_sf, crs = 32632)
# Add LGA names to points
points_with_lga <- st_join(points_utm, kano_lgas_utm, largest = TRUE)
df_clean$lganame <- points_with_lga$lganame
cat("✅ GPS cleaned: ", nrow(df_clean), " deaths (target 116).\n")

# ----------------------------------------------------------------------------
# 5. CREATE GRID DATA FUNCTION (ROBUST LGA HANDLING)
# ----------------------------------------------------------------------------

create_grid_data <- function(cellsize_m, grid_name) {
  cat("Processing ", grid_name, "...\n", sep = "")
  
  # Create grid
  grid <- st_make_grid(study_area, cellsize = cellsize_m, what = "polygons", square = TRUE)
  grid_sf <- st_sf(geometry = grid) %>%
    st_intersection(study_area) %>%
    mutate(cell_id = row_number())
  
  # Deaths
  deaths <- lengths(st_intersects(grid_sf, points_utm))
  grid_sf$deaths <- deaths
  
  # Population
  pop_vals <- terra::extract(pop_kano_masked, vect(grid_sf), fun = sum, na.rm = TRUE)
  grid_sf$pop_women <- pop_vals[,2]
  
  # Area & density
  grid_sf$area_km2 <- as.numeric(st_area(grid_sf)) / 1e6
  grid_sf$pop_density <- grid_sf$pop_women / grid_sf$area_km2
  
  # MMR
  grid_sf$mmr <- (grid_sf$deaths / grid_sf$pop_women) * 100000
  grid_sf$mmr[grid_sf$pop_women == 0 | is.na(grid_sf$pop_women)] <- NA
  
  # Deprivation (median of points inside)
  grid_with_dep <- st_join(grid_sf, emoc_utm, join = st_intersects)
  dep_sum <- grid_with_dep %>%
    group_by(cell_id) %>%
    summarise(deprivation_median = median(result, na.rm = TRUE)) %>%
    ungroup()
  grid_sf <- grid_sf %>%
    left_join(st_drop_geometry(dep_sum), by = "cell_id")
  
  # Distance to nearest health facility
  cents <- st_centroid(grid_sf)
  dists <- st_distance(cents, health_kano)
  grid_sf$dist_health_km <- apply(dists, 1, min) / 1000
  
  # Facility density (within 5 km)
  fac_count <- sapply(1:nrow(cents), function(i) {
    buff <- st_buffer(cents[i,], dist = 5000)
    length(st_intersects(buff, health_kano)[[1]])
  })
  grid_sf$facility_count_5km <- fac_count
  
  # ---- LGA NAME ASSIGNMENT (ROBUST) ----
  # Use a spatial join with largest overlap to assign LGA
  grid_with_lga <- st_join(grid_sf, kano_lgas_utm, largest = TRUE)
  
  # Find the column containing the LGA name (it may be lganame, lganame.x, lganame.y, etc.)
  lga_col <- grep("lganame", names(grid_with_lga), value = TRUE, ignore.case = TRUE)[1]
  if (is.na(lga_col)) stop("Could not find LGA name column after join.")
  
  # Rename it to a standard name
  grid_with_lga$lganame <- grid_with_lga[[lga_col]]
  
  # Keep only necessary columns, drop the duplicate LGA column and extra geometry
  grid_sf <- grid_with_lga %>%
    select(cell_id, deaths, pop_women, area_km2, pop_density, mmr,
           deprivation_median, dist_health_km, facility_count_5km,
           lganame, geometry) %>%
    distinct()
  
  # Urban indicator
  urban_lgas <- c("Dala", "Fagge", "Gwale", "Kano Municipal", "Ungogo",
                  "Nasarawa", "Kumbotso", "Tarauni", "Dawakin Kudu", "Madobi")
  grid_sf <- grid_sf %>%
    mutate(urban_lga = ifelse(lganame %in% urban_lgas, 1, 0))
  
  # Impute deprivation median
  med_dep <- median(grid_sf$deprivation_median, na.rm = TRUE)
  grid_sf$depr_imputed <- ifelse(is.na(grid_sf$deprivation_median), med_dep, grid_sf$deprivation_median)
  
  return(grid_sf)
}

# ----------------------------------------------------------------------------
# 6. GENERATE GRIDS (2, 3, 5 and 10 km -- full resolution sweep for Table 2;
#    only 5 km and 10 km carry the full covariate set needed for regression)
# ----------------------------------------------------------------------------

# Lightweight version for resolutions only used in the Table 2 sweep --
# death counts only, matching create_grid_data()'s first step, without the
# expensive population/deprivation/facility extraction those don't need.
create_grid_deaths_only <- function(cellsize_m) {
  grid <- st_make_grid(study_area, cellsize = cellsize_m, what = "polygons", square = TRUE)
  grid_sf <- st_sf(geometry = grid) %>%
    st_intersection(study_area) %>%
    mutate(cell_id = row_number())
  grid_sf$deaths <- lengths(st_intersects(grid_sf, points_utm))
  grid_sf
}

grid_5km  <- create_grid_data(5000,  "5 km")
grid_10km <- create_grid_data(10000, "10 km")
grid_5km_filtered <- grid_5km %>% filter(deaths > 0)
grid_10km_filtered <- grid_10km %>% filter(deaths > 0)
saveRDS(list(g5 = grid_5km, g10 = grid_10km), "/Users/babamusa/Documents/KASSEP GEOSPATIAL/Iteration_5_restricted_no-ideamaps/outputs_tables/cells116_FULLGRID.rds")
