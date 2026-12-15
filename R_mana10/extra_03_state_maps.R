### Session 3/03 state maps (10 herds), drawn from the saved HMM_3state_simple.csv ###
# The full 3/03 script ran out of memory while drawing these last maps, because it was also holding
# every fitted HMM. This script draws them from the exported results only.
library(tidyverse)
library(sf)
library(rnaturalearth)

hmm <- read_csv("processed_data_mana10/Session_3/HMM_3state_simple.csv", show_col_types = FALSE) |>
  mutate(id_orig = as.character(id_orig))
gl_pa <- st_read("raw_data/createdmana.shp", quiet = TRUE)
sf_use_s2(FALSE)
africa <- suppressWarnings(st_crop(st_make_valid(ne_countries(scale = 10, continent = "Africa", returnclass = "sf")),
                                   c(xmin = min(hmm$lon) - 1, xmax = max(hmm$lon) + 1,
                                     ymin = min(hmm$lat) - 1, ymax = max(hmm$lat) + 1)))
out <- "results_mana10/Session_3/03_Est HMM states_simple/figures"
cols <- c(Encamped = "#1B9E77", Exploratory = "#D95F02", Transit = "#7570B3", Unclassified = "grey")

base <- function(d, xl = range(hmm$lon), yl = range(hmm$lat)) ggplot() +
  geom_sf(data = africa) +
  geom_path(data = d, aes(lon, lat, group = ID), alpha = 0.5, linewidth = 0.25) +
  geom_sf(data = gl_pa, color = "black", fill = NA, linewidth = 0.25) +
  theme_bw() + coord_sf(xlim = xl, ylim = yl)
save <- function(p, name, w = 10, h = 7) { ggsave(file.path(out, name), p, width = w, height = h, dpi = 150); rm(p); gc() }

# All herds, faceted by ID
save(base(hmm) + geom_point(data = hmm, aes(lon, lat, color = state_fb), alpha = 0.5, size = 0.6) +
       scale_color_manual("State", values = cols) + facet_wrap(~id_orig, ncol = 4),
     "extra_01_HMM states by herd (faceted).png", w = 14, h = 10)

# One map per herd
for (h in sort(unique(hmm$id_orig))) {
  d <- filter(hmm, id_orig == h)
  save(base(d, range(d$lon), range(d$lat)) + geom_point(data = d, aes(lon, lat, color = state_fb), alpha = 0.5, size = 1) +
         scale_color_manual("State", values = cols) + labs(title = paste("ID", h)),
       paste0("extra_02_HMM states ID ", h, ".png"))
}

# One map per state (all herds)
for (s in sort(unique(hmm$state_fb))) {
  save(base(hmm) + geom_point(data = filter(hmm, state_fb == s), aes(lon, lat, color = state_fb), alpha = 0.5, size = 1) +
         scale_color_manual("State", values = cols) + labs(title = s),
       paste0("extra_03_HMM state ", s, ".png"))
}

# Probability of Transit, ID 4556 (as in the course script)
d <- filter(hmm, id_orig == "4556")
save(ggplot() + geom_path(data = d, aes(lon, lat, group = ID), alpha = 0.5, linewidth = 0.25) +
       geom_point(data = d, aes(lon, lat, color = Transit), alpha = 0.5, size = 1) +
       scale_color_distiller("Pr(Transit)", palette = "Spectral", direction = -1, limits = c(0, 1)) +
       theme_bw() + coord_equal() + labs(title = "ID 4556"),
     "extra_04_Pr Transit ID 4556.png")
cat("done\n")
