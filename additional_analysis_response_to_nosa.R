# ============================================================================
# Additional analyses requested by Dr Nosa Orobaton on Manuscript_v6_n116
# (review comments 9, 35, 43)
#   - comment 9/15: does the model control for retrospective vs prospective
#     ascertainment? -> add a cell-level "share prospective" covariate
#   - comment 35: test distance*pop_density and dist_km*deprivation
#     interactions
#   - comment 43: is place of death (facility vs home) in the model? -> add a
#     cell-level "share died in facility" covariate
# Rebuilds the exact Model 1 (5km, n=24) inputs from run_analysis_n116.R,
# then extends with the three covariates/tests above. Does not modify
# run_analysis_n116.R or its outputs_n116/ folder.
# ============================================================================

WORKDIR <- "/Users/babamusa/Documents/KASSEP GEOSPATIAL/kassep_MMR"
setwd(WORKDIR)

KASSEP_EXCEL      <- "../03_kassep_data_ADAPTED.xlsx"
PROSPECTIVE_EXCEL <- "/Users/babamusa/Downloads/prospective_va.xlsx"
STATE_SHP    <- "../NGA_State_Boundaries_V2_-6583428934468491568 (1)/grid3_nga_boundary_vaccstates.shp"
LGA_SHP      <- "../NGA_LGA_Boundaries_2_8280999904383118650/grid3_nga_boundary_vacclgas.shp"
DEPRIV_CSV   <- "../dataset-outputs.csv"
POP_RASTER   <- "nga_women_of_reproductive_age_15_49_2020.tif"

OUT <- "outputs_n116/additional_analysis_nosa"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

packages <- c("readxl", "tidyverse", "sf", "spdep", "terra", "broom", "car")
invisible(lapply(packages, library, character.only = TRUE))

# ----------------------------------------------------------------------------
# 1. Rebuild df_clean (116 deaths, with wave + place of death) -- mirrors
#    run_analysis_n116.R sections 3.1 and 4 exactly.
# ----------------------------------------------------------------------------

X03_retro <- read_excel(KASSEP_EXCEL)
X03_pros  <- read_excel(PROSPECTIVE_EXCEL) %>%
  rename(Lat = `_Please pick the location_latitude`,
         Lng = `_Please pick the location_longitude`)
X03 <- bind_rows(
  X03_retro %>% mutate(wave = "retrospective"),
  X03_pros  %>% mutate(wave = "prospective")
)

nigeria_states <- st_read(STATE_SHP, quiet = TRUE)
nigeria_lgas   <- st_read(LGA_SHP, quiet = TRUE)
state_col <- grep("state|admin", names(nigeria_states), value = TRUE, ignore.case = TRUE)[1]
kano_state <- nigeria_states %>% filter(!!sym(state_col) == "Kano")
kano_lgas  <- nigeria_lgas  %>% filter(!!sym(state_col) == "Kano")
kano_utm   <- kano_state %>% st_transform(crs = 32632)
kano_lgas_utm <- kano_lgas %>% st_transform(crs = 32632)
study_area <- kano_utm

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
points_sf  <- df_clean %>% st_as_sf(coords = c("Lng", "Lat"), crs = 4326)
points_utm <- st_transform(points_sf, crs = 32632)
points_with_lga <- st_join(points_utm, kano_lgas_utm, largest = TRUE)
df_clean$lganame <- points_with_lga$lganame

cat("df_clean rows:", nrow(df_clean),
    " | prospective:", sum(df_clean$wave == "prospective"),
    " | retrospective:", sum(df_clean$wave == "retrospective"), "\n")

place_col <- "(Id10058) Where did the deceased die?"
cat("Place of death table:\n"); print(table(df_clean[[place_col]], useNA = "ifany"))

# ----------------------------------------------------------------------------
# 2. Rebuild the 5km grid + Model 1 covariates -- mirrors create_grid_data()
#    and section 10 of run_analysis_n116.R exactly (same cellsize, same
#    filters), then joins the per-cell wave/place-of-death shares onto it.
# ----------------------------------------------------------------------------

emoc_data <- read.csv(DEPRIV_CSV)
emoc_sf  <- st_as_sf(emoc_data, coords = c("longitude", "latitude"), crs = 4326)
emoc_utm <- st_transform(emoc_sf, crs = 32632)
emoc_utm <- emoc_utm[st_intersects(emoc_utm, study_area) %>% lengths() > 0, ]

OSM_SHP <- "nga_health_facilities_osm/health_facilities_points.shp"
health_shp  <- st_read(OSM_SHP, quiet = TRUE)
health_utm  <- st_transform(health_shp, crs = 32632)
health_kano <- st_crop(health_utm, st_bbox(study_area))

pop_raster   <- rast(POP_RASTER)
bbox_wgs84   <- st_bbox(study_area %>% st_transform(4326))
pop_kano     <- crop(pop_raster, bbox_wgs84)
pop_kano_utm <- project(pop_kano, "EPSG:32632")
pop_kano_masked <- mask(pop_kano_utm, study_area)

cellsize_m <- 5000
grid <- st_make_grid(study_area, cellsize = cellsize_m, what = "polygons", square = TRUE)
grid_sf <- st_sf(geometry = grid) %>%
  st_intersection(study_area) %>%
  mutate(cell_id = row_number())

grid_sf$deaths <- lengths(st_intersects(grid_sf, points_utm))

pop_vals <- terra::extract(pop_kano_masked, vect(grid_sf), fun = sum, na.rm = TRUE)
grid_sf$pop_women <- pop_vals[,2]
grid_sf$area_km2 <- as.numeric(st_area(grid_sf)) / 1e6
grid_sf$pop_density <- grid_sf$pop_women / grid_sf$area_km2
grid_sf$mmr <- (grid_sf$deaths / grid_sf$pop_women) * 100000
grid_sf$mmr[grid_sf$pop_women == 0 | is.na(grid_sf$pop_women)] <- NA

grid_with_dep <- st_join(grid_sf, emoc_utm, join = st_intersects)
dep_sum <- grid_with_dep %>%
  group_by(cell_id) %>%
  summarise(deprivation_median = median(result, na.rm = TRUE)) %>%
  ungroup()
grid_sf <- grid_sf %>% left_join(st_drop_geometry(dep_sum), by = "cell_id")

cents <- st_centroid(grid_sf)
dists <- st_distance(cents, health_kano)
grid_sf$dist_health_km <- apply(dists, 1, min) / 1000

# ---- per-cell wave / place-of-death shares (new for this analysis) ----
points_attr <- points_utm %>%
  mutate(is_prospective  = as.integer(wave == "prospective"),
         is_facility_death = as.integer(.data[[place_col]] == "Hospital"))
pts_in_cell <- st_join(points_attr, grid_sf %>% select(cell_id), join = st_intersects)
cell_covariates <- pts_in_cell %>%
  st_drop_geometry() %>%
  group_by(cell_id) %>%
  summarise(n_deaths_cell = n(),
            n_prospective = sum(is_prospective, na.rm = TRUE),
            share_prospective = mean(is_prospective, na.rm = TRUE),
            n_facility_death = sum(is_facility_death, na.rm = TRUE),
            share_facility_death = mean(is_facility_death, na.rm = TRUE))
grid_sf <- grid_sf %>% left_join(cell_covariates, by = "cell_id")

grid_5km_filtered <- grid_sf %>% filter(deaths > 0)

# ----------------------------------------------------------------------------
# 3. Reproduce Model 1 (sanity check against manuscript's reported numbers)
# ----------------------------------------------------------------------------

reg_data <- grid_5km_filtered %>%
  filter(!is.na(mmr) & !is.na(deprivation_median) & !is.na(dist_health_km) & pop_density > 0)
coords_reg <- st_coordinates(st_centroid(reg_data))
reg_df <- data.frame(
  mmr = reg_data$mmr,
  depr = reg_data$deprivation_median,
  pop_dens = reg_data$pop_density,
  dist_km = reg_data$dist_health_km,
  share_prospective = reg_data$share_prospective,
  n_prospective = reg_data$n_prospective,
  share_facility_death = reg_data$share_facility_death,
  x = coords_reg[,1],
  y = coords_reg[,2]
)
reg_df <- na.omit(reg_df)
cat("\nreg_df rows (should be 24, matching manuscript Model 1):", nrow(reg_df), "\n")

ols1 <- lm(mmr ~ depr + pop_dens + dist_km, data = reg_df)
cat("\n--- Sanity check: reproduced Model 1 (should match manuscript beta=1.09, p=0.0037 for dist_km) ---\n")
print(summary(ols1))
write.csv(tidy(ols1), file.path(OUT, "sanity_check_model1_reproduced.csv"), row.names = FALSE)

# ----------------------------------------------------------------------------
# 4. Comment 9/15 -- retrospective/prospective covariate
# ----------------------------------------------------------------------------

cat("\n\n================ COMMENT 9/15: retrospective/prospective covariate ================\n")
cat("Distribution of share_prospective across the", nrow(reg_df), "regression cells:\n")
print(summary(reg_df$share_prospective))
cat("Cells with any prospective death:", sum(reg_df$n_prospective > 0), "of", nrow(reg_df), "\n")

ols_wave <- lm(mmr ~ depr + pop_dens + dist_km + share_prospective, data = reg_df)
print(summary(ols_wave))
write.csv(tidy(ols_wave), file.path(OUT, "comment9_model_with_wave_covariate.csv"), row.names = FALSE)
anova_wave <- anova(ols1, ols_wave)
print(anova_wave)
capture.output(anova_wave, file = file.path(OUT, "comment9_anova_wave.txt"))

# ----------------------------------------------------------------------------
# 5. Comment 35 -- interaction terms
# ----------------------------------------------------------------------------

cat("\n\n================ COMMENT 35: interaction terms ================\n")

ols_int_distpop <- lm(mmr ~ depr + pop_dens + dist_km + dist_km:pop_dens, data = reg_df)
cat("\n--- dist_km x pop_dens interaction ---\n")
print(summary(ols_int_distpop))
anova_distpop <- anova(ols1, ols_int_distpop)
print(anova_distpop)
write.csv(tidy(ols_int_distpop), file.path(OUT, "comment35_model_dist_x_popdens.csv"), row.names = FALSE)
capture.output(anova_distpop, file = file.path(OUT, "comment35_anova_dist_x_popdens.txt"))

ols_int_distdep <- lm(mmr ~ depr + pop_dens + dist_km + dist_km:depr, data = reg_df)
cat("\n--- dist_km x deprivation interaction (\"facility distance*EMOC deprivation\") ---\n")
print(summary(ols_int_distdep))
anova_distdep <- anova(ols1, ols_int_distdep)
print(anova_distdep)
write.csv(tidy(ols_int_distdep), file.path(OUT, "comment35_model_dist_x_depr.csv"), row.names = FALSE)
capture.output(anova_distdep, file = file.path(OUT, "comment35_anova_dist_x_depr.txt"))

ols_int_both <- lm(mmr ~ depr + pop_dens + dist_km + dist_km:pop_dens + dist_km:depr, data = reg_df)
cat("\n--- both interactions together ---\n")
print(summary(ols_int_both))
anova_both <- anova(ols1, ols_int_both)
print(anova_both)
write.csv(tidy(ols_int_both), file.path(OUT, "comment35_model_both_interactions.csv"), row.names = FALSE)
capture.output(anova_both, file = file.path(OUT, "comment35_anova_both.txt"))

# ----------------------------------------------------------------------------
# 6. Comment 43 -- place of death covariate
# ----------------------------------------------------------------------------

cat("\n\n================ COMMENT 43: place-of-death covariate ================\n")
cat("Distribution of share_facility_death across the", nrow(reg_df), "regression cells:\n")
print(summary(reg_df$share_facility_death))

ols_pod <- lm(mmr ~ depr + pop_dens + dist_km + share_facility_death, data = reg_df)
print(summary(ols_pod))
write.csv(tidy(ols_pod), file.path(OUT, "comment43_model_with_facility_death_share.csv"), row.names = FALSE)
anova_pod <- anova(ols1, ols_pod)
print(anova_pod)
capture.output(anova_pod, file = file.path(OUT, "comment43_anova_facility_death_share.txt"))

# ----------------------------------------------------------------------------
# 7. Save a combined summary table + full reg_df for audit
# ----------------------------------------------------------------------------

write.csv(reg_df, file.path(OUT, "reg_df_with_new_covariates.csv"), row.names = FALSE)

model_summaries <- bind_rows(
  glance(ols1)          %>% mutate(model = "Model 1 (original)"),
  glance(ols_wave)       %>% mutate(model = "+ share_prospective (comment 9)"),
  glance(ols_int_distpop) %>% mutate(model = "+ dist_km:pop_dens (comment 35a)"),
  glance(ols_int_distdep) %>% mutate(model = "+ dist_km:depr (comment 35b)"),
  glance(ols_int_both)    %>% mutate(model = "+ both interactions (comment 35c)"),
  glance(ols_pod)         %>% mutate(model = "+ share_facility_death (comment 43)")
) %>% select(model, r.squared, adj.r.squared, statistic, p.value, everything())
write.csv(model_summaries, file.path(OUT, "all_models_fit_summary.csv"), row.names = FALSE)

cat("\n\n✅ Additional analyses complete. Outputs in:", OUT, "\n")
