# Weighted sensitivity analysis. Design weights are reconstructed from LGA-level frame counts in
# "Revised Calculation and Table MMR KASSEP.docx" (population, total EAs, EAs surveyed per LGA) because the
# household-listing file has no weight variable and no EA-level frame sizes.
#   P(EA) = EAs surveyed / total EAs in the LGA (equal-probability approximation to PPS)
#   P(household | EA) = 0.9 (census); 0.9 * min(1, 15 / EA size) (sampling); EA size in sampling LGAs is estimated from the
#   LGA frame (population / total EAs) scaled by the ratio of listed households per EA to that quantity in census LGAs.
#   weight = 1 / (P(EA) * P(household | EA)), rescaled to a mean of 1.
suppressMessages({library(readxl);library(dplyr);library(sf);library(sandwich);library(lmtest);library(survey)})
setwd(".")
args <- commandArgs(TRUE); OUT <- args[1]; FRAME <- args[2]
HH_XLSX <- "data/Sharable_Final KASSEP BASELINE DATA.xlsx"
KANO <- "../NGA_State_Boundaries_V2_-6583428934468491568 (1)/grid3_nga_boundary_vaccstates.shp"
LGAS <- "../NGA_LGA_Boundaries_2_8280999904383118650/grid3_nga_boundary_vacclgas.shp"
OSM  <- "nga_health_facilities_osm/health_facilities_points.shp"
raw <- suppressMessages(read_excel(HH_XLSX, sheet = 1, .name_repair = "unique_quiet"))
hh <- raw %>% transmute(LGA = trimws(LGA), EA, Settlement_type, completed = `survey_type...654` == 1, strategy = `survey_type...10`,
  lat = as.numeric(latitude), lon = as.numeric(longitude), births = suppressWarnings(as.numeric(Number_babies_delivered)),
  still = suppressWarnings(as.numeric(number_stillbirth)), death = suppressWarnings(as.numeric(No_maternal_death)))
hh <- hh %>% filter(completed %in% TRUE, !is.na(EA), !is.na(lat), !is.na(lon), lat > 10, lat < 13, lon > 7, lon < 10)
hh$births[is.na(hh$births)] <- 0; hh$death[is.na(hh$death)] <- 0; hh$still[is.na(hh$still)] <- 0
fr <- read.csv(FRAME); stopifnot(nrow(fr) == 44)
cat("LGAs in listing not in frame:", setdiff(unique(hh$LGA), fr$LGA), "\n")
eas <- hh %>% group_by(LGA, strategy) %>% summarise(hh_n = n(), ea_n = n_distinct(EA), .groups = "drop") %>% mutate(hh_per_EA = hh_n / ea_n)
fr <- fr %>% left_join(eas, by = "LGA") %>% mutate(frame_per_EA = population / total_EAs)
k <- with(fr %>% filter(strategy == "Census"), median(hh_per_EA / frame_per_EA))
cat("Census LGAs: median listed households per EA / (population per EA) =", round(k, 4), "\n")
fr <- fr %>% mutate(ea_size = ifelse(strategy == "Census", hh_per_EA, k * frame_per_EA),
  p_ea = EAs_surveyed / total_EAs,
  p_hh = ifelse(strategy == "Census", 0.9, 0.9 * pmin(1, 15 / ea_size)),
  w_raw = 1 / (p_ea * p_hh))
print(fr %>% select(LGA, strategy, ea_size, p_ea, p_hh, w_raw) %>% mutate(across(where(is.numeric), ~round(.x, 3))) %>% as.data.frame())
hh <- hh %>% left_join(fr %>% select(LGA, w_raw), by = "LGA"); hh$w <- hh$w_raw / mean(hh$w_raw)
hh$live <- pmax(hh$births - hh$still, 0)
mmr <- function(d, b) 1e5 * sum(d$w * d$death) / sum(d$w * d[[b]])
cat("\nUnweighted per 100,000 total births:", round(1e5 * sum(hh$death) / sum(hh$births)), " weighted:", round(mmr(hh, "births")), "\n")
cat("Unweighted per 100,000 live births (births - stillbirths):", round(1e5 * sum(hh$death) / sum(hh$live)), " weighted:", round(mmr(hh, "live")), "\n")
by_s <- hh %>% group_by(strategy) %>% summarise(deaths = sum(death), births = sum(births), crude = 1e5 * sum(death) / sum(births), wtd = 1e5 * sum(w * death) / sum(w * births))
print(as.data.frame(by_s)); write.csv(by_s, file.path(OUT, "weighted_crude_by_strategy.csv"), row.names = FALSE)
# bootstrap-free design-based CI for the weighted ratio with the survey package
dsg <- svydesign(ids = ~EA, strata = ~LGA, weights = ~w, data = hh, nest = TRUE)
r <- svyratio(~death, ~births, dsg); cat("svyratio per 100,000 total births:", round(1e5 * coef(r)), " 95% CI", round(1e5 * confint(r)), "\n")
r2 <- svyratio(~death, ~live, dsg); cat("svyratio per 100,000 live births:", round(1e5 * coef(r2)), " 95% CI", round(1e5 * confint(r2)), "\n")
write.csv(data.frame(basis = c("total births", "live births"), unweighted = c(1e5 * sum(hh$death) / sum(hh$births), 1e5 * sum(hh$death) / sum(hh$live)),
  weighted = c(1e5 * coef(r), 1e5 * coef(r2)), lo = c(1e5 * confint(r)[1], 1e5 * confint(r2)[1]), hi = c(1e5 * confint(r)[2], 1e5 * confint(r2)[2])), file.path(OUT, "weighted_mmr_reconstructed.csv"), row.names = FALSE)
write.csv(fr %>% select(LGA, strategy, population, total_EAs, EAs_surveyed, ea_size, p_ea, p_hh, w_raw), file.path(OUT, "weights_by_lga.csv"), row.names = FALSE)

# distance, cells, models
kano <- st_read(KANO, quiet = TRUE); sc <- grep("state|admin", names(kano), value = TRUE, ignore.case = TRUE)[1]
kano <- kano %>% filter(!!sym(sc) == "Kano") %>% st_transform(32632)
lg <- st_read(LGAS, quiet = TRUE) %>% filter(!!sym(sc) == "Kano") %>% st_transform(32632)
fac <- st_read(OSM, quiet = TRUE) %>% st_transform(32632)
h <- st_as_sf(hh, coords = c("lon", "lat"), crs = 4326) %>% st_transform(32632)
h$dist_km <- as.numeric(st_distance(h, fac[st_nearest_feature(h, fac), ], by_element = TRUE)) / 1000
h$census <- as.integer(h$strategy == "Census"); h$urban <- as.integer(h$Settlement_type == "Urban"); h$semiurban <- as.integer(h$Settlement_type == "Semi-Urban")
res <- list()
for (cm in c(5000, 10000)) {
  g <- st_sf(geometry = st_make_grid(kano, cellsize = cm)) %>% st_intersection(kano) %>% mutate(cell_id = row_number()) %>% dplyr::select(cell_id)
  j <- st_join(h, g) %>% st_drop_geometry() %>% filter(!is.na(cell_id))
  d <- j %>% group_by(cell_id) %>% summarise(births = sum(births), deaths = sum(death), wb = sum(w * births), wd = sum(w * death),
         census_share = mean(census), dist_km = mean(dist_km), .groups = "drop") %>% filter(births > 0)
  gg <- st_centroid(g[g$cell_id %in% d$cell_id, ]); d$lga <- lg$lganame[st_nearest_feature(gg[match(d$cell_id, gg$cell_id), ], lg)]
  m <- glm(wd ~ dist_km + census_share + offset(log(wb)), family = quasipoisson, data = d)
  ct <- coeftest(m, vcov. = vcovCL(m, cluster = d$lga))
  res[[as.character(cm)]] <- data.frame(scale = paste0(cm / 1000, "km"), cells = nrow(d), term = rownames(ct), RR = exp(ct[, 1]),
     lo = exp(ct[, 1] - 1.96 * ct[, 2]), hi = exp(ct[, 1] + 1.96 * ct[, 2]), p = ct[, 4], row.names = NULL)
}
hd <- h %>% st_drop_geometry() %>% mutate(died = as.integer(death > 0)) %>% filter(!is.na(EA))
dsg2 <- svydesign(ids = ~EA, strata = ~LGA, weights = ~w, data = hd, nest = TRUE)
lg2 <- svyglm(died ~ dist_km + census + urban + semiurban, design = dsg2, family = quasibinomial)
s <- summary(lg2)$coefficients; ci <- confint(lg2)
res$hh <- data.frame(scale = "household", cells = nrow(hd), term = rownames(s), RR = exp(s[, 1]), lo = exp(ci[, 1]), hi = exp(ci[, 2]), p = s[, 4], row.names = NULL)
out <- do.call(rbind, res); print(out %>% mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(out, file.path(OUT, "weighted_models.csv"), row.names = FALSE)
