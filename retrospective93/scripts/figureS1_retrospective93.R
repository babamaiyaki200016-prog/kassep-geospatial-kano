suppressMessages({library(sf);library(dplyr);library(ggplot2)})
K <- "."; setwd(K)
OUT <- commandArgs(TRUE)[1]
x <- readRDS("outputs_n116/aisha_option1/cells_for_figures.rds"); lgas <- x$lgas; kano <- x$kano
INK <- "#0b0b0b"; INK2 <- "#52514e"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
thm <- theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
  plot.title = element_text(face = "bold", colour = INK, size = 12), plot.title.position = "plot", plot.caption.position = "plot",
  plot.subtitle = element_text(colour = INK2, size = 9.5), legend.position = "bottom",
  legend.title = element_text(colour = INK2, size = 9), legend.text = element_text(colour = INK2, size = 9),
  plot.caption = element_text(colour = INK2, size = 8, hjust = 0))
e <- read.csv("../dataset-outputs.csv") %>% st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>% st_transform(32632)
hull <- st_convex_hull(st_union(e))
va <- read.csv("combined_points_n116.csv") %>% filter(wave == "retrospective", !is.na(Lat)) %>%
  st_as_sf(coords = c("Lng", "Lat"), crs = 4326) %>% st_transform(32632)
n_inside <- sum(lengths(st_intersects(va, hull)) > 0); n_all <- nrow(va)
grid <- st_sf(geometry = st_make_grid(kano, cellsize = 5000)) %>% st_intersection(kano)
grid$deaths <- lengths(st_intersects(grid, va))
grid <- grid %>% filter(deaths > 0) %>% mutate(dcat = cut(deaths, c(0, 1, 2, Inf), labels = c("1", "2", "3 or more")))
fs1 <- ggplot() +
  geom_sf(data = kano, fill = "#fcfcfb", colour = "#9b9a94", linewidth = 0.3) +
  geom_sf(data = lgas, fill = NA, colour = "#cfcec8", linewidth = 0.15) +
  geom_sf(data = hull, fill = "#9ec5f2", colour = BLUE, alpha = 0.55, linewidth = 0.4) +
  geom_sf(data = grid, aes(fill = dcat), colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("1" = "#f6b08f", "2" = ORANGE, "3 or more" = "#9a3412"), name = "Recorded maternal deaths per 5 km cell") +
  labs(title = "IDEAMAPS EmOC deprivation covers metropolitan Kano only",
       subtitle = sprintf("Blue area: extent of IDEAMAPS points (about 9%% of the state).\n%d of %d retrospective deaths with coordinates fall inside it.", n_inside, n_all),
       caption = sprintf("Deaths are counted per 5 km grid cell (retrospective component, n = %d with coordinates);\nindividual locations are not shown.", n_all)) + thm
ggsave(file.path(OUT, "figS1_ideamaps_extent_n93.png"), fs1, width = 7.5, height = 7.5, dpi = 300, bg = "white")
cat("S1", n_inside, n_all, "\n")
