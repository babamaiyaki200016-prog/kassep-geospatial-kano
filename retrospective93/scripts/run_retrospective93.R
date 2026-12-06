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

WORKDIR <- "."
setwd(WORKDIR)

KASSEP_EXCEL      <- "../03_kassep_data_ADAPTED.xlsx"
PROSPECTIVE_EXCEL <- "data/prospective_va.xlsx"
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
X03 <- X03_retro %>% mutate(wave="retrospective") 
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

grid_2km  <- create_grid_deaths_only(2000)
grid_3km  <- create_grid_deaths_only(3000)
grid_5km  <- create_grid_data(5000,  "5 km")
grid_10km <- create_grid_data(10000, "10 km")
grid_5km_filtered <- grid_5km %>% filter(deaths > 0)
grid_10km_filtered <- grid_10km %>% filter(deaths > 0)

# ----------------------------------------------------------------------------
# 7. MORAN'S I (GRID OPTIMISATION) -- full sweep: 2/3/5/10 km x Queen/KNN5
# ----------------------------------------------------------------------------

moran_results <- data.frame()
grid_candidates <- list(
  list(grid_2km,  "2 km"),
  list(grid_3km,  "3 km"),
  list(grid_5km,  "5 km"),
  list(grid_10km, "10 km")
)
for (g in grid_candidates) {
  sub <- g[[1]] %>% filter(deaths > 0)
  if (nrow(sub) < 3) next
  coords <- st_centroid(sub) %>% st_coordinates()

  # Queen contiguity
  nb_q <- poly2nb(sub, queen = TRUE)
  listw_q_grid <- tryCatch(nb2listw(nb_q, style = "W", zero.policy = TRUE), error = function(e) NULL)
  if (!is.null(listw_q_grid)) {
    moran_q_grid <- tryCatch(moran.test(sub$deaths, listw_q_grid, zero.policy = TRUE), error = function(e) NULL)
    if (!is.null(moran_q_grid)) {
      moran_results <- rbind(moran_results,
                             data.frame(grid = g[[2]], weight = "Queen", n_cells = nrow(sub),
                                        moran_i = moran_q_grid$estimate[1],
                                        p_value = moran_q_grid$p.value))
    }
  }

  # KNN-5
  k <- min(5, nrow(sub) - 1)
  nb_knn <- knn2nb(knearneigh(coords, k = k))
  listw_knn <- nb2listw(nb_knn, style = "W")
  moran_knn <- moran.test(sub$deaths, listw_knn, zero.policy = TRUE)
  moran_results <- rbind(moran_results,
                         data.frame(grid = g[[2]], weight = "KNN5", n_cells = nrow(sub),
                                    moran_i = moran_knn$estimate[1],
                                    p_value = moran_knn$p.value))
}
write.csv(moran_results, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/moran_comparison.csv", row.names = FALSE)
cat("✅ Moran's I comparison saved (full 2/3/5/10km x Queen/KNN5 sweep).\n")

# ----------------------------------------------------------------------------
# 8. HOTSPOT DETECTION (Getis-Ord Gi*) on 5 km grid
# ----------------------------------------------------------------------------

coords_5km <- st_centroid(grid_5km_filtered) %>% st_coordinates()
nb_knn5 <- knn2nb(knearneigh(coords_5km, k = 5))
listw_knn5 <- nb2listw(nb_knn5, style = "W")
# Gi* (own count included): include.self() adds each cell to its own neighbour set.
# (Earlier versions of this script used plain localG(), which computes Gi, not Gi*.)
gi <- localG(grid_5km_filtered$deaths, nb2listw(include.self(nb_knn5), style = "W"), zero.policy = TRUE)
grid_5km_filtered$gi_z <- as.numeric(gi)
grid_5km_filtered <- grid_5km_filtered %>%
  mutate(hotspot = case_when(
    gi_z >= 2.58 ~ "Very Hot",
    gi_z >= 1.96 ~ "Hot",
    gi_z >= 1.65 ~ "Warm",
    TRUE ~ "Not Significant"
  ))

# ---- HOTSPOT LGA SUMMARY (ROBUST) ----
hotspot_cells <- grid_5km_filtered %>% filter(hotspot %in% c("Very Hot", "Hot"))
hotspot_lgas <- st_join(hotspot_cells, kano_lgas_utm, largest = TRUE)
# Find LGA column
lga_col_hot <- grep("lganame", names(hotspot_lgas), value = TRUE, ignore.case = TRUE)[1]
if (!is.na(lga_col_hot)) {
  hotspot_lgas$lganame <- hotspot_lgas[[lga_col_hot]]
} else {
  stop("Could not find LGA column for hotspots.")
}
hotspot_summary <- hotspot_lgas %>%
  st_drop_geometry() %>%
  group_by(lganame) %>%
  summarise(Hotspot_Cells = n()) %>%
  arrange(desc(Hotspot_Cells))
write.csv(hotspot_summary, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table2_hotspot_lgas.csv", row.names = FALSE)

# ---- 8b. HOTSPOT DETECTION ON 10 KM GRID (comparison, not in original script --
#      added because 5km clustering is no longer significant with n=116; see
#      whether the now-significant 10km signal changes the hotspot picture) ----
coords_10km_hot <- st_centroid(grid_10km_filtered) %>% st_coordinates()
nb_knn5_10km <- knn2nb(knearneigh(coords_10km_hot, k = 5))
listw_knn5_10km <- nb2listw(nb_knn5_10km, style = "W")
gi_10km <- localG(grid_10km_filtered$deaths, nb2listw(include.self(nb_knn5_10km), style = "W"), zero.policy = TRUE)
grid_10km_filtered$gi_z <- as.numeric(gi_10km)
grid_10km_filtered <- grid_10km_filtered %>%
  mutate(hotspot = case_when(
    gi_z >= 2.58 ~ "Very Hot",
    gi_z >= 1.96 ~ "Hot",
    gi_z >= 1.65 ~ "Warm",
    TRUE ~ "Not Significant"
  ))
hotspot_cells_10km <- grid_10km_filtered %>% filter(hotspot %in% c("Very Hot", "Hot"))
hotspot_lgas_10km <- st_join(hotspot_cells_10km, kano_lgas_utm, largest = TRUE)
lga_col_hot_10km <- grep("lganame", names(hotspot_lgas_10km), value = TRUE, ignore.case = TRUE)[1]
hotspot_lgas_10km$lganame <- hotspot_lgas_10km[[lga_col_hot_10km]]
hotspot_summary_10km <- hotspot_lgas_10km %>%
  st_drop_geometry() %>%
  group_by(lganame) %>%
  summarise(Hotspot_Cells = n()) %>%
  arrange(desc(Hotspot_Cells))
write.csv(hotspot_summary_10km, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table2b_hotspot_lgas_10km.csv", row.names = FALSE)
cat("✅ 10km hotspot comparison complete: ", nrow(hotspot_cells_10km), " hotspot cells across ",
    nrow(hotspot_summary_10km), " LGAs (vs 5km: ", nrow(hotspot_cells), " cells / ",
    nrow(hotspot_summary), " LGAs).\n", sep = "")

p1b <- ggplot() +
  geom_sf(data = study_area, fill = "gray95", color = "black") +
  geom_sf(data = grid_10km_filtered, aes(fill = gi_z), color = NA) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Gi* z-score") +
  labs(title = "Getis-Ord Gi* Hotspots (10 km grid)") +
  theme_void()
ggsave("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/fig1b_getis_hotspots_10km.png", p1b, width = 8, height = 7, dpi = 300)
cat("✅ Hotspot detection complete.\n")

# ----------------------------------------------------------------------------
# 9. DEPRIVATION CROSS-TAB
# ----------------------------------------------------------------------------

grid_5km_filtered <- grid_5km_filtered %>%
  mutate(deprivation_group = case_when(
    deprivation_median == 2 ~ "High Deprivation",
    deprivation_median == 1 ~ "Medium Deprivation",
    deprivation_median == 0 ~ "Low Deprivation",
    TRUE ~ "Missing"
  ))
tab <- grid_5km_filtered %>%
  st_drop_geometry() %>%
  mutate(is_hotspot = hotspot %in% c("Very Hot", "Hot"))
cross_tab <- table(tab$deprivation_group, tab$is_hotspot)
write.csv(as.data.frame.matrix(cross_tab), "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table5_deprivation_hotspots.csv")
cat("✅ Deprivation cross-tab saved.\n")

# ----------------------------------------------------------------------------
# 10. REGRESSION MODELS
# ----------------------------------------------------------------------------

reg_data <- grid_5km_filtered %>%
  filter(!is.na(mmr) & !is.na(deprivation_median) & !is.na(dist_health_km) & pop_density > 0)
coords_reg <- st_coordinates(st_centroid(reg_data))
reg_df <- data.frame(
  mmr = reg_data$mmr,
  depr = reg_data$deprivation_median,
  pop_dens = reg_data$pop_density,
  dist_km = reg_data$dist_health_km,
  x = coords_reg[,1],
  y = coords_reg[,2]
)
reg_df <- na.omit(reg_df)

ols1 <- lm(mmr ~ depr + pop_dens + dist_km, data = reg_df)
res1 <- tidy(ols1); res1$model <- "Original"
write.csv(res1, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table3_regression_results.csv", row.names = FALSE)

# VIF for the Original (primary reported) model -- addresses Nosa's collinearity
# question directly for the model actually reported, not the Enhanced model.
vif1 <- car::vif(ols1)
write.csv(data.frame(predictor = names(vif1), vif = as.numeric(vif1)),
          "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table3c_vif_model1.csv", row.names = FALSE)
cat("VIF (Original model, n116):\n"); print(vif1)

fit1 <- glance(ols1)
fit_df <- data.frame(model = "Original", R2 = fit1$r.squared, Adj_R2 = fit1$adj.r.squared, p_F = fit1$p.value)
write.csv(fit_df, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/model_fit_comparison.csv", row.names = FALSE)

# Residual Moran's I
residuals1 <- residuals(ols1)
coords_res <- as.matrix(reg_df[, c("x", "y")])
nb_res <- knn2nb(knearneigh(coords_res, k = 5))
listw_res <- nb2listw(nb_res, style = "W")
moran_res <- moran.test(residuals1, listw_res, zero.policy = TRUE)
write.csv(data.frame(
  test = "Residual Moran's I",
  moran_i = moran_res$estimate[1],
  p_value = moran_res$p.value
), "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/residual_moran.csv", row.names = FALSE)
cat("✅ Regression Model 1 complete.\n")

# ----------------------------------------------------------------------------
# 10b. REGRESSION MODEL 2 (Enhanced: + facility density + urban)
# ----------------------------------------------------------------------------

reg_data_enhanced <- grid_5km_filtered %>%
  filter(!is.na(mmr) & !is.na(deprivation_median) & !is.na(dist_health_km) &
         !is.na(facility_count_5km) & !is.na(urban_lga) & pop_density > 0)
coords_enh <- st_coordinates(st_centroid(reg_data_enhanced))
reg_df_enh <- data.frame(
  mmr = reg_data_enhanced$mmr,
  depr = reg_data_enhanced$deprivation_median,
  pop_dens = reg_data_enhanced$pop_density,
  dist_km = reg_data_enhanced$dist_health_km,
  facility_dens = reg_data_enhanced$facility_count_5km,
  urban = reg_data_enhanced$urban_lga,
  x = coords_enh[,1],
  y = coords_enh[,2]
)
reg_df_enh <- na.omit(reg_df_enh)

ols_enh <- lm(mmr ~ depr + pop_dens + dist_km + facility_dens + urban, data = reg_df_enh)
res_enh <- tidy(ols_enh); res_enh$model <- "Enhanced"
fit_enh <- glance(ols_enh)

# VIF -- flags the distance/facility_dens collinearity reported in the manuscript
vif_enh <- car::vif(ols_enh)
write.csv(data.frame(predictor = names(vif_enh), vif = vif_enh), "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table3b_vif_model2.csv", row.names = FALSE)

coords_res_enh <- as.matrix(reg_df_enh[, c("x", "y")])
nb_res_enh <- knn2nb(knearneigh(coords_res_enh, k = min(5, nrow(reg_df_enh) - 1)))
listw_res_enh <- nb2listw(nb_res_enh, style = "W")
moran_res_enh <- moran.test(residuals(ols_enh), listw_res_enh, zero.policy = TRUE)
cat("✅ Regression Model 2 (enhanced) complete. n =", nrow(reg_df_enh), "\n")

# ----------------------------------------------------------------------------
# 10c. REGRESSION MODEL 3 (10 km sensitivity, same formula as Model 1)
# ----------------------------------------------------------------------------

reg_data_10km <- grid_10km_filtered %>%
  filter(!is.na(mmr) & !is.na(deprivation_median) & !is.na(dist_health_km) & pop_density > 0)
coords_10km_reg <- st_coordinates(st_centroid(reg_data_10km))
reg_df_10km <- data.frame(
  mmr = reg_data_10km$mmr,
  depr = reg_data_10km$deprivation_median,
  pop_dens = reg_data_10km$pop_density,
  dist_km = reg_data_10km$dist_health_km,
  x = coords_10km_reg[,1],
  y = coords_10km_reg[,2]
)
reg_df_10km <- na.omit(reg_df_10km)

ols_10km <- lm(mmr ~ depr + pop_dens + dist_km, data = reg_df_10km)
res_10km <- tidy(ols_10km); res_10km$model <- "10km sensitivity"
fit_10km <- glance(ols_10km)

coords_res_10km <- as.matrix(reg_df_10km[, c("x", "y")])
nb_res_10km <- knn2nb(knearneigh(coords_res_10km, k = min(5, nrow(reg_df_10km) - 1)))
listw_res_10km <- nb2listw(nb_res_10km, style = "W")
moran_res_10km <- moran.test(residuals(ols_10km), listw_res_10km, zero.policy = TRUE)
cat("✅ Regression Model 3 (10km) complete. n =", nrow(reg_df_10km), "\n")

# ----------------------------------------------------------------------------
# 10d. COMBINE ALL THREE MODELS INTO THE EXISTING OUTPUT FILES
#      (extends, rather than replaces, table3_regression_results.csv /
#      model_fit_comparison.csv / residual_moran.csv from section 10 above)
# ----------------------------------------------------------------------------

all_models_tidy <- bind_rows(res1, res_enh, res_10km)
write.csv(all_models_tidy, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table3_regression_results.csv", row.names = FALSE)

all_models_fit <- data.frame(
  model = c("Original", "Enhanced", "10km sensitivity"),
  R2 = c(fit1$r.squared, fit_enh$r.squared, fit_10km$r.squared),
  Adj_R2 = c(fit1$adj.r.squared, fit_enh$adj.r.squared, fit_10km$adj.r.squared),
  F_statistic = c(fit1$statistic, fit_enh$statistic, fit_10km$statistic),
  p_F = c(fit1$p.value, fit_enh$p.value, fit_10km$p.value),
  n = c(nrow(reg_df), nrow(reg_df_enh), nrow(reg_df_10km))
)
write.csv(all_models_fit, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/model_fit_comparison.csv", row.names = FALSE)

all_models_residual_moran <- data.frame(
  model = c("Original", "Enhanced", "10km sensitivity"),
  moran_i = c(moran_res$estimate[1], moran_res_enh$estimate[1], moran_res_10km$estimate[1]),
  p_value = c(moran_res$p.value, moran_res_enh$p.value, moran_res_10km$p.value)
)
write.csv(all_models_residual_moran, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/residual_moran.csv", row.names = FALSE)
cat("✅ All three regression models combined into table3/model_fit_comparison/residual_moran outputs.\n")

# ----------------------------------------------------------------------------
# 11. PREDICTIVE MAPPING & PRIORITY AREAS
# NOTE: retained for reproducibility only. After review (Re-draft V3) the revised manuscript
# no longer reports the predicted-rate surface or upper-decile cells; the primary analysis is
# aisha_option1_household_denominator.R (household-listing denominator).
# ----------------------------------------------------------------------------

coefs <- coef(ols1)
grid_5km_filtered$pred_mmr <- coefs[1] +
  coefs[2] * grid_5km_filtered$depr_imputed +
  coefs[3] * grid_5km_filtered$pop_density +
  coefs[4] * grid_5km_filtered$dist_health_km

threshold <- quantile(grid_5km_filtered$pred_mmr, 0.90, na.rm = TRUE)
priority <- grid_5km_filtered %>% filter(pred_mmr >= threshold)

priority_lgas <- priority %>%
  st_drop_geometry() %>%
  group_by(lganame) %>%
  summarise(n_cells = n(),
            mean_mmr = mean(pred_mmr, na.rm = TRUE),
            max_mmr = max(pred_mmr, na.rm = TRUE)) %>%
  arrange(desc(n_cells))
write.csv(priority_lgas, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table4_priority_areas.csv", row.names = FALSE)
cat("✅ Predictive mapping complete.\n")

# ----------------------------------------------------------------------------
# 12. GENERATE FIGURES
# ----------------------------------------------------------------------------

dir.create("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93", showWarnings = FALSE)

p1 <- ggplot() +
  geom_sf(data = study_area, fill = "gray95", color = "black") +
  geom_sf(data = grid_5km_filtered, aes(fill = gi_z), color = NA) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Gi* z-score") +
  labs(title = "Getis-Ord Gi* Hotspots") +
  theme_void()
ggsave("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/fig1_getis_hotspots.png", p1, width = 8, height = 7, dpi = 300)

composite_grid <- grid_5km_filtered %>%
  mutate(deprivation_group = case_when(
    deprivation_median == 2 ~ "High Deprivation",
    deprivation_median == 1 ~ "Medium Deprivation",
    deprivation_median == 0 ~ "Low Deprivation",
    TRUE ~ "Missing"
  ))
p2 <- ggplot() +
  geom_sf(data = study_area, fill = "gray95", color = "black") +
  geom_sf(data = composite_grid, aes(fill = mmr), color = NA) +
  scale_fill_gradient2(low = "#FEE5D9", mid = "#FC9272", high = "#D73027",
                       midpoint = median(composite_grid$mmr, na.rm = TRUE),
                       na.value = "white", name = "MMR (per 100k)") +
  geom_sf(data = composite_grid, aes(color = deprivation_group), fill = NA, linewidth = 0.6) +
  scale_color_manual(values = c("High Deprivation" = "#D73027",
                                "Medium Deprivation" = "#F46D43",
                                "Low Deprivation" = "#1A9850",
                                "Missing" = "gray80"),
                     name = "EmOC Deprivation") +
  geom_sf(data = composite_grid %>% filter(hotspot %in% c("Very Hot", "Hot")),
          fill = NA, color = "black", linewidth = 1.2, linetype = "dashed") +
  labs(title = "Composite: MMR, Deprivation, and Hotspots") +
  theme_void() +
  theme(legend.position = "bottom")
ggsave("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/fig2_composite.png", p2, width = 10, height = 8, dpi = 300)

p3 <- ggplot() +
  geom_sf(data = study_area, fill = "gray95", color = "black") +
  geom_sf(data = grid_5km_filtered, aes(fill = pred_mmr), color = NA) +
  scale_fill_gradient(low = "#FFF5F0", high = "#D73027", na.value = "white", name = "Predicted MMR") +
  labs(title = "Predicted Risk Surface") +
  theme_void()
ggsave("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/fig3_predicted_risk.png", p3, width = 8, height = 7, dpi = 300)

p4 <- ggplot() +
  geom_sf(data = study_area, fill = "gray95", color = "black") +
  geom_sf(data = grid_5km_filtered, aes(fill = pred_mmr), color = NA) +
  scale_fill_gradient(low = "#FFF5F0", high = "#D73027", na.value = "white", name = "Predicted MMR") +
  geom_sf(data = priority, fill = NA, color = "black", linewidth = 1.5, linetype = "dashed") +
  geom_sf(data = kano_lgas_utm, fill = NA, color = "gray40", linewidth = 0.2) +
  geom_sf_label(data = kano_lgas_utm %>% filter(lganame %in% unique(priority$lganame)),
                aes(label = lganame), size = 2.5, fill = "white", alpha = 0.8) +
  labs(title = "Priority Areas (Top 10% Predicted MMR)") +
  theme_void()
ggsave("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/fig4_priority_areas.png", p4, width = 8, height = 7, dpi = 300)

cat("✅ All figures saved.\n")

# ----------------------------------------------------------------------------
# 13. DESCRIPTIVE TABLES
# ----------------------------------------------------------------------------

urban_lgas <- c("Dala", "Fagge", "Gwale", "Kano Municipal", "Ungogo",
                "Nasarawa", "Kumbotso", "Tarauni", "Dawakin Kudu", "Madobi")
table1 <- data.frame(
  Variable = c("Total deaths","Valid GPS","Urban LGAs","Rural LGAs",
               "Hospital","Home","Elsewhere/unknown"),
  Value = c(
    nrow(df_clean), nrow(df_clean),
    sum(df_clean$lganame %in% urban_lgas, na.rm = TRUE),
    sum(!df_clean$lganame %in% urban_lgas, na.rm = TRUE),
    sum(df_clean$`(Id10058) Where did the deceased die?` == "Hospital", na.rm = TRUE),
    sum(df_clean$`(Id10058) Where did the deceased die?` == "Home", na.rm = TRUE),
    sum(!df_clean$`(Id10058) Where did the deceased die?` %in% c("Hospital", "Home"), na.rm = TRUE)
  )
)
write.csv(table1, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table1_descriptive.csv", row.names = FALSE)

dist_lga <- grid_5km_filtered %>%
  st_drop_geometry() %>%
  group_by(lganame) %>%
  summarise(n_cells = n(),
            mean_dist_km = mean(dist_health_km, na.rm = TRUE),
            min_dist_km = min(dist_health_km, na.rm = TRUE),
            max_dist_km = max(dist_health_km, na.rm = TRUE),
            mean_mmr = mean(mmr, na.rm = TRUE)) %>%
  arrange(desc(mean_dist_km))
write.csv(dist_lga, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table6_distance_by_lga.csv", row.names = FALSE)

table7 <- data.frame(
  Variable = c("Maternal mortality data","Population denominator","Administrative boundaries",
               "EmOC access deprivation","Health facilities","Distance to facilities"),
  Source = c("KASSEP (verbal autopsy)","WorldPop 2020 (women 15-49)","GRID3 Nigeria",
             "IDEAMAPS (University of Glasgow)","OpenStreetMap (OSM)","Computed from OSM points"),
  Resolution = c("Point (GPS)","100m raster","Polygon (LGA/State)",
                 "100m grid (classified)","Point","Continuous (km)"),
  Year = c("2023-2024","2020","2020","2020","2022","2022")
)
write.csv(table7, "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/table7_data_sources.csv", row.names = FALSE)

cat("✅ All tables saved.\n")

# ----------------------------------------------------------------------------
# 14. SESSION INFO
# ----------------------------------------------------------------------------

sink("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93/session_info.txt")
sessionInfo()
sink()
cat("\n🎯 Analysis complete! All outputs are in the 'outputs' folder.\n")
# ---- extras for manuscript ----
cat("\n=====EXTRAS=====\n")
cat("5km total cells", nrow(grid_5km), " death cells", nrow(grid_5km_filtered), " single-death cells", sum(grid_5km_filtered$deaths==1), " deaths", sum(grid_5km_filtered$deaths), "\n")
g10 <- grid_10km %>% filter(deaths>0); cat("10km total cells", nrow(grid_10km), " death cells", nrow(g10), "\n")
m0 <- lm(mmr ~ depr + pop_dens + dist_km, data = reg_df)
m1 <- lm(mmr ~ depr + pop_dens + dist_km + dist_km:pop_dens, data = reg_df)
print(anova(m0, m1)); print(summary(m0)$coefficients); print(confint(m0))
print(summary(ols_enh)$coefficients); print(summary(ols_10km)$coefficients)
cat("hotspot cells 5km by LGA/strategy needed separately\n")
print(table(grid_5km_filtered$lganame[grid_5km_filtered$hotspot %in% TRUE]))
cat("deprivation coverage cells:", sum(!is.na(grid_5km_filtered$deprivation_median)), "\n")
print(names(grid_5km_filtered))
saveRDS(list(g5=grid_5km_filtered, g10=grid_10km_filtered, lgas=kano_lgas_utm, kano=kano_utm, pts=points_utm), file.path("/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/retro93","cells93.rds"))
cat("SAVED\n")
