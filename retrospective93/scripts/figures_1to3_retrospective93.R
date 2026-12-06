# Figures 1-3 for the manuscript, restricted to the 93 retrospective deaths.
# Input: cells93.rds saved by run_retrospective93.R (grid cells with deaths, Gi* z-scores, deprivation, LGAs).
suppressMessages({library(sf);library(dplyr);library(ggplot2)})
args <- commandArgs(TRUE); IN <- args[1]; OUT <- args[2]
x <- readRDS(IN); g5 <- x$g5; g10 <- x$g10; lgas <- x$lgas; kano <- x$kano
INK <- "#0b0b0b"; INK2 <- "#52514e"; BLUE <- "#2a78d6"; RED <- "#c8321f"; GREY <- "#d9d8d3"
thm <- theme_minimal(base_size = 11) + theme(
  panel.grid = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
  plot.title = element_text(face = "bold", colour = INK, size = 12), plot.title.position = "plot", plot.caption.position = "plot",
  plot.subtitle = element_text(colour = INK2, size = 9.5), legend.position = "bottom",
  legend.title = element_text(colour = INK2, size = 9), legend.text = element_text(colour = INK2, size = 9),
  plot.caption = element_text(colour = INK2, size = 8, hjust = 0))
is_hot <- function(d) d$hotspot %in% c("Very Hot", "Hot")
lab_for <- function(g) {  # LGA label at the centroid of its hotspot cells
  h <- g[is_hot(g), ]; if (!nrow(h)) return(NULL)
  h$lganame[is.na(h$lganame)] <- "Unassigned"
  ag <- h %>% group_by(lganame) %>% summarise(n = n(), .groups = "drop")
  ct <- st_centroid(ag); cbind(st_drop_geometry(ag), st_coordinates(ct))
}
hotmap <- function(g, title, sub, cap, file) {
  g$cls <- factor(ifelse(is_hot(g), "Hotspot (Gi* z of 1.96 or more)", "Cell with deaths, not a hotspot"),
                  c("Hotspot (Gi* z of 1.96 or more)", "Cell with deaths, not a hotspot"))
  lb <- lab_for(g); lb <- lb[order(-lb$n, lb$lganame), ]
  lst <- paste0(lb$lganame, ifelse(lb$n > 1, paste0(" (", lb$n, ")"), ""), collapse = ", ")
  sub <- paste0(sub, "\nHotspot LGAs (cells): ", lst, ".")
  p <- ggplot() +
    geom_sf(data = kano, fill = "#fcfcfb", colour = "#9b9a94", linewidth = 0.3) +
    geom_sf(data = lgas, fill = NA, colour = "#e1e0db", linewidth = 0.15) +
    geom_sf(data = g, aes(fill = cls), colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = c(RED, "#9ec5f2"), name = NULL) +
    labs(title = title, subtitle = sub, caption = cap) + thm
  ggsave(file.path(OUT, file), p, width = 7.5, height = 7.5, dpi = 300, bg = "white")
}
n5 <- sum(is_hot(g5)); l5 <- length(unique(g5$lganame[is_hot(g5)]))
n10 <- sum(is_hot(g10)); l10 <- length(unique(g10$lganame[is_hot(g10)]))
hotmap(g5, "Hotspots of recorded maternal deaths, 5 km grid",
       sprintf("%d hotspot cells in %d LGAs among %d cells with at least one death (93 retrospective deaths).", n5, l5, nrow(g5)),
       "Getis-Ord Gi*, five nearest neighbours. Global Moran's I at 5 km: KNN5 0.205 (p<0.0001), Queen 0.162 (p=0.068).",
       "fig1_hotspots_5km_n93.png")
hotmap(g10, "Hotspots of recorded maternal deaths, 10 km grid (scale comparison)",
       sprintf("%d hotspot cells in %d LGAs among %d cells with at least one death (93 retrospective deaths).", n10, l10, nrow(g10)),
       "Getis-Ord Gi*, five nearest neighbours. Global Moran's I at 10 km: Queen 0.324 (p=0.0033), KNN5 0.308 (p<0.0001).",
       "fig2_hotspots_10km_n93.png")
# Figure 3: composite
g5$dgrp <- factor(case_when(g5$deprivation_median == 2 ~ "High", g5$deprivation_median == 1 ~ "Moderate",
                            g5$deprivation_median == 0 ~ "Low", TRUE ~ "No IDEAMAPS data"),
                  c("High", "Moderate", "Low", "No IDEAMAPS data"))
f3 <- ggplot() +
  geom_sf(data = kano, fill = "#fcfcfb", colour = "#9b9a94", linewidth = 0.3) +
  geom_sf(data = lgas, fill = NA, colour = "#e1e0db", linewidth = 0.15) +
  geom_sf(data = g5, aes(fill = mmr, colour = dgrp), linewidth = 0.5) +
  geom_sf(data = g5[is_hot(g5), ], fill = NA, colour = INK, linewidth = 0.9, linetype = "22") +
  scale_fill_gradient(low = "#fde0d2", high = "#a02a1c", name = "Recorded death rate\nper 100,000 women 15-49") +
  scale_colour_manual(values = c("High" = "#c8321f", "Moderate" = "#f19a3e", "Low" = "#1a9850", "No IDEAMAPS data" = "#c9c8c2"), name = "EmOC deprivation") +
  labs(title = "Recorded maternal death rate, EmOC deprivation and hotspots, 5 km cells",
       subtitle = sprintf("%d cells with at least one death (93 retrospective deaths); dashed black outlines mark the %d hotspot cells.", nrow(g5), n5),
       caption = "Deprivation (IDEAMAPS) is available only in metropolitan Kano.\nThe rate has no surveyed-population denominator and is shown for description only.") +
  thm + theme(legend.box = "vertical")
ggsave(file.path(OUT, "fig3_composite_5km_n93.png"), f3, width = 7.5, height = 8.2, dpi = 300, bg = "white")
cat("hot5", n5, l5, "hot10", n10, l10, "\n"); print(table(g5$dgrp)); print(table(g5$lganame[is_hot(g5)]))
