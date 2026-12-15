# Figure S1: observed (used) vs available covariate distributions of the RSF data (no new model fitting)
suppressMessages({library(tidyverse)})
out <- commandArgs(TRUE)[1]
d <- read_csv("processed_data_mana10/Session_5/dat_presabs_covars.csv", show_col_types = FALSE) |>
  drop_na(dist2pop, dist2water, ndvi) |>
  transmute(set = if_else(obs == 1, "Used", "Available"),
            `Distance to water (km)` = dist2water / 1000,
            `Distance to settlements (km)` = dist2pop / 1000,
            NDVI = ndvi) |>
  pivot_longer(-set, names_to = "covariate")
q <- d |> filter(set == "Used") |> summarise(q95 = quantile(value, 0.95), .by = covariate)
p <- ggplot(d, aes(value, fill = set, colour = set)) +
  geom_density(alpha = 0.35, adjust = 1.2) +
  geom_vline(data = q, aes(xintercept = q95), linetype = "dashed") +
  facet_wrap(~covariate, scales = "free", ncol = 3) +
  scale_fill_manual(NULL, values = c(Available = "grey55", Used = "#1b7837")) +
  scale_colour_manual(NULL, values = c(Available = "grey40", Used = "#1b7837")) +
  labs(x = NULL, y = "Density") + theme_bw(base_size = 11) + theme(legend.position = "top")
ggsave(out, p, width = 9, height = 3.4, dpi = 300)
print(q)
