# Restricted analysis: IDEAMAPS deprivation layer removed (93 retrospective deaths)
# Input: Iteration_4 cells93.rds (g5, g10 cell data). Output: ../outputs_tables
suppressMessages({library(sf); library(dplyr); library(broom); library(car); library(spdep)})
BASE <- "/Users/babamusa/Documents/KASSEP GEOSPATIAL"
x <- readRDS(file.path(BASE, "Iteration_4_retrospective-93_final/outputs_tables/cells93.rds"))
OUT <- file.path(BASE, "Iteration_5_restricted_no-ideamaps/outputs_tables")

prep <- function(g, need_enh = FALSE) {
  g <- g %>% filter(!is.na(mmr), !is.na(dist_health_km), pop_density > 0)
  if (need_enh) g <- g %>% filter(!is.na(facility_count_5km), !is.na(urban_lga))
  cc <- st_coordinates(st_centroid(g))
  d <- st_drop_geometry(g) %>% transmute(mmr, depr = deprivation_median, pop_dens = pop_density,
        dist_km = dist_health_km, facility_dens = facility_count_5km, urban = urban_lga,
        x = cc[,1], y = cc[,2])
  d
}
rmoran <- function(m, d) {
  nb <- knn2nb(knearneigh(as.matrix(d[, c("x","y")]), k = min(5, nrow(d) - 1)))
  mt <- moran.test(residuals(m), nb2listw(nb, style = "W"), zero.policy = TRUE)
  c(moran_i = unname(mt$estimate[1]), p_value = mt$p.value)
}
specs <- list(
  list("Original",          prep(x$g5),       mmr ~ pop_dens + dist_km),
  list("Enhanced",          prep(x$g5, TRUE), mmr ~ pop_dens + dist_km + facility_dens + urban),
  list("10km sensitivity",  prep(x$g10),      mmr ~ pop_dens + dist_km))
tid <- list(); fit <- list(); mor <- list(); vifs <- list()
for (s in specs) {
  m <- lm(s[[3]], data = s[[2]]); d <- s[[2]]
  tid[[s[[1]]]] <- tidy(m, conf.int = TRUE) %>% mutate(model = s[[1]])
  g <- glance(m)
  fit[[s[[1]]]] <- data.frame(model = s[[1]], R2 = g$r.squared, Adj_R2 = g$adj.r.squared,
                              F_statistic = g$statistic, p_F = g$p.value, n = nrow(d))
  mor[[s[[1]]]] <- data.frame(model = s[[1]], t(rmoran(m, d)))
  if (length(coef(m)) > 3) vifs[[s[[1]]]] <- data.frame(model = s[[1]], predictor = names(vif(m)), vif = as.numeric(vif(m)))
}
w <- function(l, f) write.csv(bind_rows(l), file.path(OUT, f), row.names = FALSE)
w(tid, "table3_regression_no_ideamaps.csv"); w(fit, "model_fit_no_ideamaps.csv")
w(mor, "residual_moran_no_ideamaps.csv"); w(vifs, "vif_no_ideamaps.csv")

# Like-for-like check: Original model with and without depr on the 21 IDEAMAPS cells
d21 <- prep(x$g5) %>% filter(!is.na(depr))
cmp <- bind_rows(
  tidy(lm(mmr ~ depr + pop_dens + dist_km, d21), conf.int = TRUE) %>% mutate(model = "with depr (n=21)"),
  tidy(lm(mmr ~ pop_dens + dist_km, d21), conf.int = TRUE) %>% mutate(model = "without depr (same 21 cells)"))
write.csv(cmp, file.path(OUT, "same21_with_vs_without_depr.csv"), row.names = FALSE)
cat("5km cells with MMR:", nrow(prep(x$g5)), " with IDEAMAPS:", nrow(d21), "\n")
print(bind_rows(fit)); print(bind_rows(mor)); print(bind_rows(tid) %>% mutate(across(where(is.numeric), ~signif(.x,3))) %>% select(model,term,estimate,conf.low,conf.high,p.value)); print(cmp %>% mutate(across(where(is.numeric), ~signif(.x,3))) %>% select(model,term,estimate,p.value))
print(bind_rows(vifs))
