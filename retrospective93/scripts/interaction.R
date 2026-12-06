suppressMessages({library(sf);library(dplyr);library(terra);library(MASS);library(sandwich);library(lmtest)})
P <- "./"
OUT <- "/private/tmp/claude-501/-Users-babamusa/ed71b5a4-dda0-4391-85c5-86c9cd125c59/scratchpad/interaction/"
fg <- readRDS(paste0(P,"outputs_n116/aisha_option1/cells_for_figures.rds"))
r0 <- rast(paste0(P,"nga_women_of_reproductive_age_15_49_2020.tif"))
kb <- vect(st_transform(st_union(fg$kano), crs(r0)))
r <- crop(r0, ext(kb)); cat("raster cropped:", ncell(r), "cells\n")
res <- list()
for (lab in c("5km","10km")) {
  g <- if (lab=="5km") fg$g5 else fg$g10
  g <- g %>% filter(births > 0)
  v <- vect(st_transform(g, crs(r)))
  pw <- terra::extract(r, v, fun = sum, na.rm = TRUE)[,2]
  g$area_km2 <- as.numeric(st_area(g))/1e6
  g$dens <- pw / g$area_km2
  d <- st_drop_geometry(g) %>% filter(!is.na(dens))
  d$ldens <- log(d$dens + 1)
  d$ldens_c <- d$ldens - mean(d$ldens); d$dist_c <- d$dist_km - mean(d$dist_km)
  cat("\n=====",lab,"cells",nrow(d),"deaths",sum(d$deaths),"\n")
  m0 <- glm(deaths ~ dist_c + census_share + ldens_c + offset(log(births)), family=poisson, data=d)
  m1 <- glm(deaths ~ dist_c*ldens_c + census_share + offset(log(births)), family=poisson, data=d)
  lr <- anova(m0, m1, test="Chisq"); print(lr)
  ct <- coeftest(m1, vcov.=vcovCL(m1, cluster=d$lga))
  print(round(ct,4))
  ci <- exp(ct["dist_c:ldens_c",1] + c(-1.96,1.96)*ct["dist_c:ldens_c",2])
  nb0 <- tryCatch(glm.nb(deaths ~ dist_c + census_share + ldens_c + offset(log(births)), data=d), error=function(e) NULL)
  nb1 <- tryCatch(glm.nb(deaths ~ dist_c*ldens_c + census_share + offset(log(births)), data=d), error=function(e) NULL)
  nbp <- if(!is.null(nb0)&&!is.null(nb1)) anova(nb0, nb1)$`Pr(Chi)`[2] else NA
  res[[lab]] <- data.frame(scale=lab, cells=nrow(d), deaths=sum(d$deaths),
     RR_interaction=exp(ct["dist_c:ldens_c",1]), lo=ci[1], hi=ci[2], p_cluster_SE=ct["dist_c:ldens_c",4],
     p_LRT_poisson=lr$`Pr(>Chi)`[2], p_LRT_negbin=nbp,
     RR_dist_adj_density=exp(coef(m0)["dist_c"]))
}
out <- do.call(rbind,res); print(out); write.csv(out, paste0(OUT,"interaction_density_x_distance.csv"), row.names=FALSE)
