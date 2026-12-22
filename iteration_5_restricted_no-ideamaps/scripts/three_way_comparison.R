# Three result sets (93 retrospective deaths):
#  1 Full grid: all cells in Kano (zero-death cells included), IDEAMAPS term with median imputation outside metro Kano
#  2 Death cells only, with IDEAMAPS (cells that have IDEAMAPS data) -- as in Iteration 4
#  3 Death cells only, IDEAMAPS removed
suppressMessages({library(sf); library(dplyr); library(broom); library(car); library(spdep)})
BASE <- "/Users/babamusa/Documents/KASSEP GEOSPATIAL/Iteration_5_restricted_no-ideamaps"
x <- readRDS(file.path(BASE, "outputs_tables/cells93_FULLGRID.rds")); OUT <- file.path(BASE, "outputs_tables")
prep <- function(g, deaths_only, need_depr, enh = FALSE) {
  g <- g %>% filter(!is.na(mmr), !is.na(dist_health_km), pop_density > 0)
  if (deaths_only) g <- g %>% filter(deaths > 0)
  if (need_depr) g <- g %>% filter(!is.na(deprivation_median))
  cc <- st_coordinates(suppressWarnings(st_centroid(g)))
  st_drop_geometry(g) %>% transmute(deaths, mmr, depr = if (need_depr) deprivation_median else depr_imputed,
    pop_dens = pop_density, dist_km = dist_health_km, facility_dens = facility_count_5km, urban = urban_lga, x = cc[,1], y = cc[,2])
}
rm_ <- function(m, d) { nb <- knn2nb(knearneigh(as.matrix(d[,c("x","y")]), k = 5))
  mt <- moran.test(residuals(m), nb2listw(nb, style="W"), zero.policy=TRUE); c(unname(mt$estimate[1]), mt$p.value) }
sets <- list(
 "1 Full grid (IDEAMAPS imputed)" = list(deaths_only=FALSE, need_depr=FALSE, f=TRUE),
 "2 Death cells + IDEAMAPS"       = list(deaths_only=TRUE,  need_depr=TRUE,  f=TRUE),
 "3 Death cells, no IDEAMAPS"     = list(deaths_only=TRUE,  need_depr=FALSE, f=FALSE))
tid <- fit <- list()
for (res in c("g5","g10")) for (nm in names(sets)) { s <- sets[[nm]]; d <- prep(x[[res]], s$deaths_only, s$need_depr)
  fm <- if (s$f) mmr ~ depr + pop_dens + dist_km else mmr ~ pop_dens + dist_km
  m <- lm(fm, d); r <- rm_(m, d); g <- glance(m); lab <- paste(ifelse(res=="g5","5km","10km"), nm)
  tid[[lab]] <- tidy(m, conf.int=TRUE) %>% mutate(analysis = lab)
  fit[[lab]] <- data.frame(analysis=lab, cells=nrow(d), cells_with_death=sum(d$deaths>0), deaths=sum(d$deaths), R2=g$r.squared, adjR2=g$adj.r.squared, p_F=g$p.value, resid_moran=r[1], resid_moran_p=r[2]) }
write.csv(bind_rows(tid), file.path(OUT,"three_way_coefficients.csv"), row.names=FALSE)
write.csv(bind_rows(fit), file.path(OUT,"three_way_fit.csv"), row.names=FALSE)
options(width=200); print(bind_rows(fit) %>% mutate(across(where(is.numeric), ~signif(.x,3))))
print(bind_rows(tid) %>% filter(term!="(Intercept)") %>% mutate(across(where(is.numeric), ~signif(.x,3))) %>% select(analysis,term,estimate,conf.low,conf.high,p.value))
# Global Moran's I of death counts, full grid vs death cells
for (res in c("g5","g10")) { g <- x[[res]]
  for (lab in c("full","death cells")) { s <- if (lab=="full") g else filter(g, deaths>0)
    cc <- st_coordinates(suppressWarnings(st_centroid(s))); lw <- nb2listw(knn2nb(knearneigh(cc,k=5)), style="W")
    mt <- moran.test(s$deaths, lw); cat(res, lab, "n =", nrow(s), "Moran I =", round(mt$estimate[1],3), "p =", signif(mt$p.value,3), "\n") } }
