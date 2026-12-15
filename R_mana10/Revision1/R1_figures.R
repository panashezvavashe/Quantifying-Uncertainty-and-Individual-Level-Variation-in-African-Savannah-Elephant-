### Revision 1: publication versions of the figures queried by the reviewers ###
# Refits the models with exactly the specifications of the session scripts and redraws Figures 8, 9, 14-23, 25, 26 and
# Appendices 1, 3-6 with readable text, units on every axis, rug plots of used locations, a common map extent in
# UTM 35S with scale bars, and without the duplicated panels of Figure 23.
# Run from the project root:  Rscript R_mana10/Revision1/R1_figures.R
# Output: TIFF (600 dpi, LZW) in the manuscript folder 'Figures_for_upload'; PNG (300 dpi) in results_mana10/Revision1/figures

suppressMessages({
  library(tidyverse); library(sf); library(terra); library(tidyterra); library(patchwork); library(ggspatial)
  library(glmmTMB); library(mgcv); library(gratia); library(brms); library(bayesplot); library(tidybayes)
  library(inlabru); library(fmesher); library(exactextractr)
})
options(mc.cores = 3)
set.seed(2026)
UP <- "results_mana10/manuscript/Draft_14 NOV 2026/revesion 1/Figures_for_upload"
PNG <- "results_mana10/Revision1/figures"
FIT <- "results_mana10/Revision1/fits"
for (d in c(UP, PNG, FIT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }
cached <- function(name, expr) {
  f <- file.path(FIT, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- expr; saveRDS(x, f); x
}
save_fig <- function(p, name, w = 180, h = 120) {
  ggsave(file.path(UP, paste0(name, ".tif")), p, width = w, height = h, units = "mm", dpi = 600, compression = "lzw",
         bg = "white")
  ggsave(file.path(PNG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, bg = "white")
  msg("saved", name)
}
theme_set(theme_bw(base_size = 10) +
            theme(strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold"),
                  panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold")))
tags <- plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
cov_lab <- c(dist2pop = "Distance to settlements (km)", dist2water = "Distance to water (km)", ndvi = "NDVI")
to_nat <- function(cov, x) if (cov == "ndvi") x else x / 1000
log_lab <- function(b) { r <- diff(range(log10(b[is.finite(b) & b > 0]), na.rm = TRUE))
  if (is.finite(r) && r > 2) scales::label_log()(b) else scales::label_number(drop0trailing = TRUE)(b) }
pretty_par <- function(x) {
  x <- sub("^b_", "", x); x <- sub("^mu(Exploratory|Transit)_", "\\1: ", x)
  x <- sub("ndvi_s$", "NDVI", x); x <- sub("dist2pop_s$", "Distance to settlements", x)
  x <- sub("dist2water_s$", "Distance to water", x); x <- sub("^shape$", "Gamma shape", x)
  x <- sub("tree$", "tree cover", x); x <- sub("shrub$", "shrub cover", x)
  x <- sub("lulcHerbaceouswetland", "herbaceous wetland", x); x <- sub("lulc", "", x); x }
state_cols <- c(Encamped = "#d95f02", Exploratory = "#1b9e77", Transit = "#7570b3")

study <- st_read("raw_data/createdmana.shp", quiet = TRUE) |> st_transform(32735)

################################################################################
### RSF data and models (Session 5/02 specification)
################################################################################
msg("RSF models")
rsf <- read_csv("processed_data_mana10/Session_5/dat_presabs_covars.csv", show_col_types = FALSE) |>
  mutate(id = as.character(id)) |> drop_na(dist2pop, dist2water, ndvi) |>
  mutate(across(c(dist2pop, dist2water, ndvi), ~ c(scale(.x)), .names = "{.col}_s"),
         wts = if_else(obs == 1, 1, 5000))
mu <- sapply(rsf[c("dist2pop", "dist2water", "ndvi")], mean); sdv <- sapply(rsf[c("dist2pop", "dist2water", "ndvi")], sd)
used <- rsf |> filter(obs == 1)
q_used <- sapply(c("dist2pop", "dist2water", "ndvi"), function(v) quantile(used[[v]], c(0.025, 0.975)))
rug_dat <- used |> slice_sample(n = 3000) |> select(dist2pop, dist2water, ndvi) |>
  pivot_longer(everything(), names_to = "cov") |> mutate(x = ifelse(cov == "ndvi", value, value / 1000))

rsf_glm <- cached("rsf_glm", glm(obs ~ dist2pop_s + dist2water_s + ndvi_s, data = rsf, family = binomial(), weights = wts))
rsf_gam <- cached("rsf_gam", gam(obs ~ s(dist2pop_s, k = 5, bs = "cr") + s(dist2water_s, k = 5, bs = "cr") +
                                   s(ndvi_s, k = 5, bs = "cr"), data = rsf, family = binomial(), weights = wts,
                                 method = "REML"))
rsf_mix <- cached("rsf_mix", {
  tmp <- glmmTMB(obs ~ dist2pop_s + dist2water_s + ndvi_s + (1 | id) + (0 + dist2pop_s | id) + (0 + dist2water_s | id) +
                   (0 + ndvi_s | id), family = binomial(), data = rsf, doFit = FALSE, weights = wts)
  tmp$parameters$theta[1] <- log(1e3); tmp$mapArg <- list(theta = factor(c(NA, 1:3)))
  fitTMB(tmp)
})

# RSS curves relative to the covariate mean (others at their mean = 0 on the standardised scale)
grid_for <- function(cov, range_nat = NULL) {
  r <- if (is.null(range_nat)) range(rsf[[cov]]) else range_nat
  x <- seq(r[1], r[2], length.out = 200)
  nd <- tibble(dist2pop_s = 0, dist2water_s = 0, ndvi_s = 0)[rep(1, 200), ]
  nd[[paste0(cov, "_s")]] <- (x - mu[cov]) / sdv[cov]
  list(x = x, nd = nd)
}
lin_rss <- function(beta, V, cov, g) {
  k <- paste0(cov, "_s"); z <- g$nd[[k]]
  tibble(cov = cov, x = to_nat(cov, g$x), est = exp(beta[k] * z), lo = exp(beta[k] * z - 1.96 * sqrt(V[k, k]) * abs(z)),
         hi = exp(beta[k] * z + 1.96 * sqrt(V[k, k]) * abs(z)))
}
covs <- c("dist2pop", "dist2water", "ndvi")
glm_c <- map_dfr(covs, function(v) lin_rss(coef(rsf_glm), vcov(rsf_glm), v, grid_for(v))) |> mutate(model = "GLM")
mix_c <- map_dfr(covs, function(v) lin_rss(fixef(rsf_mix)$cond, vcov(rsf_mix)$cond, v, grid_for(v))) |>
  mutate(model = "Mixed-effects RSF (population)")
gam_c <- map_dfr(covs, function(v) {
  g <- grid_for(v, q_used[, v]); ref <- as.numeric(predict(rsf_gam, tibble(dist2pop_s = 0, dist2water_s = 0, ndvi_s = 0)))
  p <- predict(rsf_gam, g$nd, se.fit = TRUE); p$fit <- as.numeric(p$fit); p$se.fit <- as.numeric(p$se.fit)
  tibble(cov = v, x = to_nat(v, g$x), est = exp(p$fit - ref), lo = exp(p$fit - 1.96 * p$se.fit - ref),
         hi = exp(p$fit + 1.96 * p$se.fit - ref))
}) |> mutate(model = "GAM (central 95% of used locations)")
re <- coef(rsf_mix)$cond$id
ind_c <- map_dfr(covs, function(v) {
  g <- grid_for(v); k <- paste0(v, "_s")
  map_dfr(rownames(re), ~ tibble(cov = v, x = to_nat(v, g$x), est = exp(re[.x, k] * g$nd[[k]]), id = .x))
})
rss_panel <- function(d, title, ind = FALSE) {
  shade <- tibble(cov = covs, xmin = NA_real_,
                  xmax = sapply(covs, function(v) to_nat(v, max(rsf[[v]]))))
  shade$xmin <- c(q_used[2, "dist2pop"] / 1000, q_used[2, "dist2water"] / 1000, q_used[2, "ndvi"])
  p <- ggplot(d, aes(x, est)) +
    geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf), inherit.aes = FALSE,
              fill = "grey85", alpha = 0.6) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "red3") +
    geom_rug(data = rug_dat, aes(x = x), inherit.aes = FALSE, sides = "b", alpha = 0.15, length = unit(0.03, "npc")) +
    scale_y_log10(labels = log_lab) + facet_wrap(~ factor(cov, covs, cov_lab), scales = "free", strip.position = "bottom") +
    labs(x = NULL, y = "RSS (log scale)", title = title) + theme(strip.placement = "outside",
                                                                  strip.background = element_blank())
  if (ind) p + geom_line(aes(colour = id), linewidth = 0.5) + scale_colour_brewer("Elephant", palette = "Paired") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1))) +
    theme(legend.position = "bottom", legend.key.width = unit(0.5, "cm"), legend.text = element_text(size = 8))
  else p + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.3) + geom_line(colour = "steelblue4")
}
fig8 <- rss_panel(glm_c, "Population-level RSF (GLM)") / rss_panel(gam_c, "Generalized additive model") /
  rss_panel(mix_c, "Mixed-effects RSF, population level (95% CI)") /
  rss_panel(ind_c, "Mixed-effects RSF, individual elephants", ind = TRUE) + tags
save_fig(fig8, "Figure_08", 180, 240)

# common map extent (used locations + 20 km) and covariate stack on the RSF grid
ext_map <- ext(min(used$x) - 2e4, max(used$x) + 2e4, min(used$y) - 2e4, max(used$y) + 2e4)
d2w <- crop(rast("rasters_mana10/dist2water_rsf.tif"), ext_map)
d2p <- crop(rast("rasters_mana10/dist2pop_rsf.tif"), ext_map)
ndvi <- rast("rasters_mana10/ndvi_rsf.nc")
ndvi_mean <- crop(mean(ndvi, na.rm = TRUE), ext_map)
grid_df <- as.data.frame(c(d2p, d2w, ndvi_mean), xy = TRUE) |> setNames(c("x", "y", "dist2pop", "dist2water", "ndvi")) |>
  drop_na() |> mutate(dist2pop_s = (dist2pop - mu["dist2pop"]) / sdv["dist2pop"],
                      dist2water_s = (dist2water - mu["dist2water"]) / sdv["dist2water"],
                      ndvi_s = (ndvi - mu["ndvi"]) / sdv["ndvi"])
map_theme <- function(p, sb_data = NULL, sb_text = "black") p +
  geom_sf(data = study, fill = NA, colour = "white", linewidth = 0.5, inherit.aes = FALSE) +
  annotation_scale(data = sb_data, location = "bl", width_hint = 0.25, text_cex = 0.6, bar_cols = c("black", "white"),
                   text_col = sb_text) +
  coord_sf(crs = st_crs(32735), datum = st_crs(32735), xlim = c(ext_map$xmin, ext_map$xmax),
           ylim = c(ext_map$ymin, ext_map$ymax), expand = FALSE) +
  scale_x_continuous(breaks = seq(680e3, 840e3, 40e3), labels = function(b) b / 1000) +
  scale_y_continuous(breaks = seq(8180e3, 8280e3, 20e3), labels = function(b) b / 1000) +
  labs(x = "Easting (km, UTM 35S)", y = "Northing (km)") +
  theme(axis.text = element_text(size = 7), panel.spacing.x = unit(6, "mm"))
Xg <- model.matrix(~ dist2pop_s + dist2water_s + ndvi_s, grid_df)[, -1]
lp_se <- function(beta, V) { b <- beta[colnames(Xg)]; V <- V[colnames(Xg), colnames(Xg)]
  tibble(fit = drop(Xg %*% b), se = sqrt(rowSums((Xg %*% V) * Xg))) }
Xp <- predict(rsf_gam, grid_df, type = "lpmatrix")[, -1]; Vp <- vcov(rsf_gam)[-1, -1]
pg <- list(fit = drop(Xp %*% coef(rsf_gam)[-1]), se.fit = sqrt(rowSums((Xp %*% Vp) * Xp))); rm(Xp)
maps9 <- bind_rows(
  bind_cols(grid_df[, 1:2], lp_se(coef(rsf_glm), vcov(rsf_glm)), model = "GLM"),
  bind_cols(grid_df[, 1:2], tibble(fit = as.numeric(pg$fit), se = as.numeric(pg$se.fit)), model = "GAM"),
  bind_cols(grid_df[, 1:2], lp_se(fixef(rsf_mix)$cond, vcov(rsf_mix)$cond), model = "GLMM")) |>
  group_by(model) |> mutate(fit = fit - median(fit)) |> ungroup() |> mutate(model = factor(model, c("GLM", "GAM", "GLMM")))
lims <- quantile(maps9$fit[maps9$model != "GAM"], c(0.005, 0.995))
sb1 <- tibble(model = factor("GLM", levels(maps9$model)))
f9a <- map_theme(ggplot(maps9) + geom_raster(aes(x, y, fill = fit)) + facet_wrap(~ model) +
                   scale_fill_viridis_c("log relative\nintensity", limits = lims, oob = scales::squish), sb1)
f9b <- map_theme(ggplot(maps9) + geom_raster(aes(x, y, fill = se)) + facet_wrap(~ model) +
                   scale_fill_viridis_c("SE of log\nintensity", option = "rocket", trans = "log10", labels = log_lab), sb1, "white")
save_fig(f9a / f9b + tags, "Figure_09", 180, 125)
rm(rsf_gam); gc()

################################################################################
### Bayesian RSFs (Session 6/05 specification)
################################################################################
msg("INLA RSFs")
opts <- list(control.inla = list(int.strategy = "eb", strategy = "adaptive"), inla.mode = "experimental")
rsf$idf <- factor(rsf$id)
b_glm <- cached("inla_glm", bru(~ Intercept(1) + dist2pop_s + dist2water_s + ndvi_s,
                                formula = obs ~ Intercept + dist2pop_s + dist2water_s + ndvi_s, data = rsf,
                                family = "binomial", weights = rsf$wts, options = opts))
b_mix <- cached("inla_mix", bru(~ Intercept(1) + dist2pop_s + dist2water_s + ndvi_s +
    id_int(idf, model = "iid", hyper = list(theta = list(initial = log(1e-6), fixed = TRUE))) +
    id_dist2pop(idf, weights = dist2pop_s, model = "iid", hyper = list(theta = list(initial = log(1), fixed = FALSE, prior = "pc.prec", param = c(1, 0.05)))) +
    id_dist2water(idf, weights = dist2water_s, model = "iid", hyper = list(theta = list(initial = log(1), fixed = FALSE, prior = "pc.prec", param = c(1, 0.05)))) +
    id_ndvi(idf, weights = ndvi_s, model = "iid", hyper = list(theta = list(initial = log(1), fixed = FALSE, prior = "pc.prec", param = c(1, 0.05)))),
  formula = obs ~ Intercept + dist2pop_s + dist2water_s + ndvi_s + id_int + id_dist2pop + id_dist2water + id_ndvi,
  family = "binomial", data = rsf, weights = rsf$wts,
  options = c(opts, list(control.fixed = list(mean = 0, prec = list(dist2pop_s = 1e-4, dist2water_s = 1e-4, ndvi_s = 1e-4))))))
mesh <- fm_mesh_2d(loc = as.matrix(used[, c("x", "y")]), max.edge = c(10000, 50000), cutoff = 5000)
spde <- INLA::inla.spde2.pcmatern(mesh, prior.range = c(10000, 0.05), prior.sigma = c(1, 0.01))
b_grf <- cached("inla_grf", bru(~ Intercept(1) + dist2pop_s + dist2water_s + ndvi_s + grf(cbind(x, y), model = spde),
                                formula = obs ~ Intercept + dist2pop_s + dist2water_s + ndvi_s + grf, data = rsf,
                                family = "binomial", weights = rsf$wts, options = opts))
inla_rss <- function(fit, label) map_dfr(covs, function(v) {
  g <- grid_for(v); p <- predict(fit, g$nd, ~ exp(dist2pop_s + dist2water_s + ndvi_s), n.samples = 500)
  tibble(cov = v, x = to_nat(v, g$x), est = p$mean, lo = p$q0.025, hi = p$q0.975, model = label)
})
fig14 <- rss_panel(inla_rss(b_glm, "a"), "Bayesian RSF, fixed effects") /
  rss_panel(inla_rss(b_mix, "b"), "Bayesian RSF with individual random slopes (population level)") /
  rss_panel(inla_rss(b_grf, "c"), "Bayesian RSF with Gaussian random field") + tags
save_fig(fig14, "Figure_14", 180, 190)

msg("INLA maps")
pred_grid <- grid_df |> filter(row_number() %% 2 == 0)  # every 2nd cell (~900 m) keeps the maps light
pred_grid <- pred_grid[fm_basis(mesh, loc = as.matrix(pred_grid[, c("x", "y")]), full = TRUE)$ok, ]  # inside the mesh
p_glm <- predict(b_glm, pred_grid, ~ dist2pop_s + dist2water_s + ndvi_s, n.samples = 100)
p_mix <- predict(b_mix, pred_grid, ~ dist2pop_s + dist2water_s + ndvi_s, n.samples = 100)
p_grf <- predict(b_grf, pred_grid, ~ dist2pop_s + dist2water_s + ndvi_s + grf, n.samples = 100)
m15 <- bind_rows(p_glm |> mutate(model = "GLM"), p_mix |> mutate(model = "GLMM"), p_grf |> mutate(model = "GLM + GRF")) |>
  group_by(model) |> mutate(mean = mean - median(mean)) |> ungroup() |>
  mutate(model = factor(model, c("GLM", "GLMM", "GLM + GRF")))
lims <- quantile(m15$mean, c(0.01, 0.99))
sb2 <- tibble(model = factor("GLM", levels(m15$model)))
f15a <- map_theme(ggplot(m15) + geom_tile(aes(x, y, fill = mean), width = 905, height = 905) + facet_wrap(~ model) +
                    scale_fill_viridis_c("log relative\nintensity", limits = lims, oob = scales::squish), sb2)
f15b <- map_theme(ggplot(m15) + geom_tile(aes(x, y, fill = sd), width = 905, height = 905) + facet_wrap(~ model) +
                    scale_fill_viridis_c("posterior SD", option = "rocket", trans = "log10", labels = log_lab), sb2, "white")
save_fig(f15a / f15b + tags, "Figure_15", 180, 125)

pix <- fm_pixels(mesh, dims = c(250, 250), mask = TRUE)
pix_xy <- st_coordinates(pix); pix$x <- pix_xy[, 1]; pix$y <- pix_xy[, 2]
gp <- predict(b_grf, pix, ~ grf, n.samples = 100) |> st_drop_geometry() |> bind_cols(as_tibble(pix_xy))
f16a <- map_theme(ggplot(gp) + geom_raster(aes(X, Y, fill = mean)) + scale_fill_viridis_c("field mean"))
f16b <- map_theme(ggplot(gp) + geom_raster(aes(X, Y, fill = sd)) + scale_fill_viridis_c("field SD", option = "rocket"),
                  sb_text = "white")
f16c <- map_theme(ggplot() + gg(mesh, edge.color = "grey60", int.color = "blue", ext.color = "black") +
                    geom_point(data = used |> slice_sample(n = 8000), aes(x, y), size = 0.05, alpha = 0.4))
save_fig((f16a | f16b) / f16c + plot_layout(heights = c(1, 1.6)) + tags, "Figure_16", 180, 175)
rm(b_glm, b_mix, b_grf, p_glm, p_mix, p_grf); gc()

################################################################################
### Bayesian step-length model (Session 6/01 and 6/02 specification)
################################################################################
msg("step-length model")
st <- read_csv("processed_data_mana10/Session_5/dat_presabs_covars.csv", show_col_types = FALSE) |>
  mutate(id = as.character(id)) |> filter(obs == 1)
st <- bayesmove::prep_data(st, coord.names = c("x", "y"), id = "id") |> drop_na(dist2pop:ndvi) |>
  mutate(across(c(dist2pop:ndvi), ~ c(scale(.x)), .names = "{.col}_s")) |> filter(step > 0)
flat <- c(prior(normal(0, 5), class = "Intercept"), prior(normal(0, 5), class = "b"), prior(gamma(0.1, 0.1), class = "shape"))
regp <- c(prior(normal(6, 1), class = "Intercept"), prior(normal(0, 0.5), class = "b"), prior(gamma(2, 0.1), class = "shape"))
form <- step ~ ndvi_s + dist2pop_s + dist2water_s
pr1 <- cached("brms_prior_flat", brm(form, st, Gamma(link = "log"), prior = flat, sample_prior = "only", chains = 2,
                                     cores = 2, iter = 2000, seed = 2026, refresh = 0))
pr2 <- cached("brms_prior_reg", brm(form, st, Gamma(link = "log"), prior = regp, sample_prior = "only", chains = 2,
                                    cores = 2, iter = 2000, seed = 2026, refresh = 0))
fb <- cached("brms_step", brm(form, st, Gamma(link = "log"), prior = regp, sample_prior = "yes", chains = 4, cores = 3,
                              iter = 2000, warmup = 1000, seed = 2026, refresh = 0))
inla_st <- cached("inla_step", bru(~ Intercept(1) + ndvi_s + dist2pop_s + dist2water_s,
  formula = step ~ Intercept + ndvi_s + dist2pop_s + dist2water_s, family = "gamma", data = st,
  options = list(control.fixed = list(mean = 0, prec = 4, mean.intercept = 6, prec.intercept = 1),
                 control.family = list(hyper = list(prec = list(prior = "loggamma", param = c(2, 0.1)))))))
step_lab <- "Step length (m, log scale)"
ppc_theme <- theme_bw(base_size = 9) + theme(legend.position = "inside", legend.position.inside = c(0.15, 0.8),
  legend.background = element_blank(), plot.tag = element_text(face = "bold"), panel.grid.minor = element_blank())
ppc <- function(fit, title) pp_check(fit, ndraws = 50) +
  scale_x_log10(breaks = scales::breaks_log(n = 4, base = 10), labels = scales::label_log(),
                guide = guide_axis(check.overlap = TRUE)) +
  labs(x = step_lab, y = "Density", title = title) + ppc_theme
eta <- generate(inla_st, st, ~ Intercept + ndvi_s + dist2pop_s + dist2water_s, n.samples = 50)
shp <- inla_st$summary.hyperpar$mean[1]
yrep <- apply(exp(eta), 2, function(m) rgamma(length(m), shape = shp, rate = shp / m))
yrep_df <- as_tibble(yrep, .name_repair = "unique") |> pivot_longer(everything(), names_to = "draw")
f17d <- ggplot() + geom_density(data = yrep_df, aes(value, group = draw, colour = "yrep"), linewidth = 0.2, key_glyph = "path") +
  geom_density(data = st, aes(step, colour = "y"), linewidth = 0.8, key_glyph = "path") +
  scale_colour_manual(NULL, values = c(y = "#011f4b", yrep = "#b3cde0"), labels = c(y = "observed", yrep = "replicated")) +
  scale_x_log10(breaks = scales::breaks_log(n = 4, base = 10), labels = scales::label_log(),
                guide = guide_axis(check.overlap = TRUE)) +
  labs(x = step_lab, y = "Density", title = "Posterior predictive, INLA fit") + ppc_theme
fig17 <- (ppc(pr1, "Prior predictive, wide priors") | ppc(pr2, "Prior predictive, regularising priors")) /
  (ppc(fb, "Posterior predictive, brms fit") | f17d) + tags
save_fig(fig17, "Figure_17", 180, 150)

ce <- conditional_effects(fb, effects = c("dist2pop_s", "dist2water_s", "ndvi_s"))
st_mu <- sapply(st[c("dist2pop", "dist2water", "ndvi")], mean); st_sd <- sapply(st[c("dist2pop", "dist2water", "ndvi")], sd)
ce_df <- map_dfr(covs, function(v) { d <- ce[[paste0(v, "_s")]]
  tibble(cov = v, x = to_nat(v, d[[paste0(v, "_s")]] * st_sd[v] + st_mu[v]), est = d$estimate__, lo = d$lower__, hi = d$upper__) })
rug_st <- st |> slice_sample(n = 3000) |> select(all_of(covs)) |> pivot_longer(everything(), names_to = "cov") |>
  mutate(x = ifelse(cov == "ndvi", value, value / 1000))
fig18 <- ggplot(ce_df, aes(x, est)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.3) +
  geom_line(colour = "steelblue4") +
  geom_rug(data = rug_st, aes(x = x), inherit.aes = FALSE, sides = "b", alpha = 0.15, length = unit(0.03, "npc")) +
  facet_wrap(~ factor(cov, covs, cov_lab), scales = "free_x", strip.position = "bottom") +
  labs(x = NULL, y = "Expected 3-h step length (m)") + theme(strip.placement = "outside", strip.background = element_blank())
save_fig(fig18, "Figure_18", 180, 75)

pars <- c("b_Intercept", "b_ndvi_s", "b_dist2pop_s", "b_dist2water_s", "shape")
plab <- c(b_Intercept = "Intercept", b_ndvi_s = "NDVI", b_dist2pop_s = "Distance to settlements",
          b_dist2water_s = "Distance to water", shape = "Gamma shape")
dr <- as_draws_df(fb)
pp <- bind_rows(
  tibble(par = "b_Intercept", value = dr$prior_Intercept, type = "Prior"), tibble(par = "b_Intercept", value = dr$b_Intercept, type = "Posterior"),
  map_dfr(c("b_ndvi_s", "b_dist2pop_s", "b_dist2water_s"), ~ bind_rows(tibble(par = .x, value = dr$prior_b, type = "Prior"),
                                                                       tibble(par = .x, value = dr[[.x]], type = "Posterior"))),
  tibble(par = "shape", value = dr$prior_shape, type = "Prior"), tibble(par = "shape", value = dr$shape, type = "Posterior"))
zoom <- pp |> filter(type == "Posterior") |> group_by(par) |>
  summarise(lo = median(value) - 20 * IQR(value), hi = median(value) + 20 * IQR(value))
pp <- pp |> left_join(zoom, by = "par") |> filter(value >= lo, value <= hi)
f19a <- ggplot(pp, aes(value, fill = type)) + geom_density(alpha = 0.5, colour = NA, adjust = 1.5) +
  facet_wrap(~ factor(par, pars, plab), scales = "free", nrow = 1, labeller = label_wrap_gen(13)) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3), guide = guide_axis(check.overlap = TRUE)) +
  scale_fill_manual(NULL, values = c(Prior = "grey50", Posterior = "steelblue")) +
  labs(x = "Parameter value (x-axis: posterior median ± 20 × IQR)", y = "Density") +
  theme(legend.position = "top", axis.text = element_text(size = 7), strip.text = element_text(size = 8))
post <- dr |> select(b_ndvi_s, b_dist2pop_s, b_dist2water_s) |> pivot_longer(everything(), names_to = "par")
f19b <- ggplot(post, aes(value, factor(par, pars, plab))) + stat_halfeye(fill = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red3") + labs(x = "Effect per SD (log scale)", y = NULL)
f19c <- ggplot(post, aes(exp(value), factor(par, pars, plab))) + stat_halfeye(fill = "steelblue") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "red3") + labs(x = "Multiplicative effect per SD\non mean step length", y = NULL)
save_fig(f19a / (f19b | f19c) + tags, "Figure_19", 180, 140)

color_scheme_set("blue")
lab_pars <- function(p) p + theme_bw(base_size = 9) + theme(legend.position = "right", plot.tag = element_text(face = "bold"),
                                                            strip.text = element_text(size = 7)) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3))
fa <- list(labeller = as_labeller(pretty_par))
f20 <- lab_pars(mcmc_trace(fb, pars = pars, facet_args = fa) + labs(x = "Iteration (post warm-up)")) /
  lab_pars(mcmc_rank_overlay(fb, pars = pars, facet_args = fa) + labs(x = "Rank")) + tags
save_fig(f20, "Figure_20", 180, 170)
rm(pr1, pr2, fb, inla_st, eta, yrep, yrep_df); gc()

################################################################################
### Behavioural states and vegetation (Session 6/03 specification)
################################################################################
msg("multinomial models")
hmm <- read_csv("processed_data_mana10/Session_3/HMM_3state_MultImp_covar.csv", show_col_types = FALSE)
tree <- rast("rasters_mana10/tree_prop_50m.tif"); shrub <- rast("rasters_mana10/shrub_prop_50m.tif")
hmm$tree <- extract(tree, as.matrix(hmm[, c("x", "y")]))[[1]]
hmm$shrub <- extract(shrub, as.matrix(hmm[, c("x", "y")]))[[1]]
lulc <- rast("rasters_mana10/lulc.tif")
pts <- project(vect(as.matrix(hmm[, c("x", "y")]), crs = "epsg:32735"), crs(lulc))
hmm$lulc <- as.character(extract(lulc, pts)[[2]])
hmm <- hmm |> mutate(state_vit = factor(state_vit, levels = c("Encamped", "Exploratory", "Transit")))
hmm_lc <- hmm |> mutate(lulc = factor(lulc, levels = c("Tree cover", "Shrubland", "Grassland", "Cropland", "Herbaceous wetland"))) |>
  drop_na(lulc)
mpri <- c(prior(normal(0, 1.5), class = "Intercept", dpar = "muExploratory"), prior(normal(0, 1.5), class = "Intercept", dpar = "muTransit"),
          prior(normal(0, 1), class = "b", dpar = "muExploratory"), prior(normal(0, 1), class = "b", dpar = "muTransit"))
m_tree <- cached("mn_tree", brm(state_vit ~ tree, hmm, categorical(link = "logit"), prior = mpri, chains = 4, cores = 3,
                                iter = 2000, seed = 2026, refresh = 0))
m_shrub <- cached("mn_shrub", brm(state_vit ~ shrub, hmm, categorical(link = "logit"), prior = mpri, chains = 4, cores = 3,
                                  iter = 2000, seed = 2026, refresh = 0))
m_lc <- cached("mn_lulc", brm(state_vit ~ lulc, hmm_lc, categorical(link = "logit"), prior = mpri, chains = 4, cores = 3,
                              iter = 2000, seed = 2026, refresh = 0))
conv <- function(fit) {
  p <- grep("^b_", variables(fit), value = TRUE)
  lab_pars(mcmc_trace(fit, pars = p, facet_args = fa) + labs(x = "Iteration (post warm-up)")) |
    lab_pars(mcmc_rank_overlay(fit, pars = p, facet_args = fa) + labs(x = "Rank"))
}
save_fig(conv(m_tree) / conv(m_shrub) + tags + plot_layout(guides = "collect"), "Figure_21", 180, 210)
fa5 <- list(labeller = as_labeller(function(x) str_wrap(pretty_par(x), 16)), ncol = 5)
p_lc <- grep("^b_", variables(m_lc), value = TRUE)
save_fig(lab_pars(mcmc_trace(m_lc, pars = p_lc, facet_args = fa5) + labs(x = "Iteration (post warm-up)")) /
           lab_pars(mcmc_rank_overlay(m_lc, pars = p_lc, facet_args = fa5) + labs(x = "Rank")) + tags +
           plot_layout(guides = "collect"), "Figure_22", 180, 200)
cep <- function(fit, v, xl) {
  d <- conditional_effects(fit, effects = v, categorical = TRUE)[[1]]
  ggplot(d, aes(.data[[v]], estimate__, colour = cats__, fill = cats__)) +
    geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = 0.25, colour = NA) + geom_line(linewidth = 0.8) +
    geom_rug(data = hmm |> slice_sample(n = 3000), aes(x = .data[[v]]), inherit.aes = FALSE, sides = "b", alpha = 0.1) +
    scale_colour_manual("Behavioural state", values = state_cols) + scale_fill_manual("Behavioural state", values = state_cols) +
    scale_y_continuous(limits = c(0, 1)) + labs(x = xl, y = "Predicted probability")
}
fig23 <- (cep(m_tree, "tree", "Tree-cover proportion (within ~50 m)") | cep(m_shrub, "shrub", "Shrub-cover proportion (within ~50 m)")) +
  plot_layout(guides = "collect") + tags & theme(legend.position = "bottom")
save_fig(fig23, "Figure_23", 180, 90)
rm(m_tree, m_shrub, m_lc, hmm, hmm_lc); gc()

################################################################################
### Seasonal home ranges (Session 2/03 and 6/04 specification)
################################################################################
msg("home ranges")
load("processed_data_mana10/Session_2/AKDE_contours.RData")  # akde_sf
trk <- read_csv("processed_data_mana10/Session_1/cleaned_tracks.csv", show_col_types = FALSE)
win <- trk |> mutate(season = if_else(month(date) %in% 5:10, "dry", "wet"),
                     season_year = if_else(month(date) <= 4, year(date) - 1, year(date)),
                     season_label = paste(season, season_year)) |>
  group_by(id) |> mutate(burst = consecutive_id(season_label)) |> group_by(id, burst) |>
  filter(as.numeric(difftime(max(date), min(date), units = "days")) >= 30) |> group_by(id) |>
  mutate(burst = consecutive_id(burst)) |> ungroup() |> mutate(burst_id = paste(id, burst, sep = "_")) |>
  summarise(.by = c(id, burst_id, season, season_label), start = min(date), end = max(date))
a95 <- akde_sf |> filter(level == "95%") |> inner_join(win |> select(burst_id, season, season_label, start, end), by = c("id" = "burst_id"))
a95 <- st_transform(a95, 32735)
hr_maps <- map(sort(unique(a95$id_orig)), function(i) {
  d <- a95 |> filter(id_orig == i)
  bb <- st_bbox(d); dy <- bb[["ymax"]] - bb[["ymin"]]
  ggplot(d) + geom_sf(aes(colour = season), fill = NA, linewidth = 0.4, key_glyph = "path") +
    scale_colour_manual("Season", values = c(wet = "#2c7fb8", dry = "#d95f0e"), labels = c(wet = "Wet (Nov–Apr)", dry = "Dry (May–Oct)")) +
    annotation_scale(location = "bl", width_hint = 0.35, text_cex = 0.5, height = unit(0.12, "cm")) +
    coord_sf(datum = NA, ylim = c(bb[["ymin"]] - 0.3 * dy, bb[["ymax"]])) + labs(title = paste("Elephant", i)) +
    theme(plot.title = element_text(size = 8, face = "bold"), axis.text = element_blank(), axis.ticks = element_blank())
})
save_fig(wrap_plots(hr_maps, ncol = 5) + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         "Figure_25", 180, 88)

ndvi_t <- time(ndvi)
a95$ndvi_var <- pmap_dbl(list(st_geometry(a95), a95$start, a95$end), function(g, s, e) {
  idx <- which(ndvi_t >= as_date(s) & ndvi_t <= as_date(e)); if (!length(idx)) return(NA)
  exact_extract(app(ndvi[[idx]], "sd", na.rm = TRUE), st_sf(geometry = st_sfc(g, crs = 32735)), "mean", progress = FALSE)
})
srast <- c(rast("rasters_mana10/dist2water_rsf.tif"), rast("rasters_mana10/shrub_prop_rsf.tif")); names(srast) <- c("dist2water", "shrub_prop")
hr <- a95 |> cbind(exact_extract(srast, a95, "mean", progress = FALSE)) |>
  rename(dist2water = mean.dist2water, shrub_prop = mean.shrub_prop) |>
  mutate(across(c(ndvi_var, dist2water, shrub_prop), ~ c(scale(.x)), .names = "{.col}_s"),
         area = as.numeric(st_area(geometry)) / 1e6) |> st_drop_geometry()
hpri <- c(prior(normal(8.16, 1.5), class = "Intercept"), prior(normal(0, 0.5), class = "b"),
          prior(exponential(2), class = "sd"), prior(exponential(2), class = "sigma"))
hform <- area ~ ndvi_var_s + dist2water_s + shrub_prop_s + (1 | id_orig)
h_pr <- cached("hr_prior", brm(hform, hr, lognormal(), prior = hpri, sample_prior = "only", chains = 2, cores = 2,
                               iter = 2000, seed = 2026, refresh = 0))
h_fit <- cached("hr_fit", brm(hform, hr, lognormal(), prior = hpri, chains = 4, cores = 3, iter = 2000, warmup = 1000,
                              seed = 2026, control = list(adapt_delta = 0.9), refresh = 0))
alab <- "Seasonal home-range area (km², log scale)"
alab <- "Area (km², log scale)"
pp26 <- theme_bw(base_size = 9) + theme(legend.position = "inside", legend.position.inside = c(0.8, 0.8),
  legend.background = element_blank(), plot.tag = element_text(face = "bold"), plot.title = element_text(size = 9),
  panel.grid.minor = element_blank())
f26a <- pp_check(h_pr, ndraws = 50) + scale_x_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_log()) +
  labs(x = alab, y = "Density", title = "Prior predictive check") + pp26
f26b <- pp_check(h_fit, ndraws = 100) + scale_x_log10(breaks = c(10, 100, 1000, 10000), labels = scales::label_comma()) +
  labs(x = alab, y = "Density", title = "Posterior predictive check") + pp26
hpost <- as_draws_df(h_fit) |> select(b_ndvi_var_s, b_dist2water_s, b_shrub_prop_s) |> pivot_longer(everything())
hlab <- c(b_ndvi_var_s = "NDVI variability", b_dist2water_s = "Distance to water", b_shrub_prop_s = "Shrub-cover proportion")
f26c <- ggplot(hpost, aes(value, factor(name, names(hlab), hlab))) + stat_halfeye(fill = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red3") + labs(x = "Effect per SD\n(log area)", y = NULL, title = "Coefficients") +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) + theme(plot.title = element_text(size = 9))
hv <- c(ndvi_var = "NDVI variability (temporal SD)", dist2water = "Mean distance to water (km)", shrub_prop = "Shrub-cover proportion")
hm <- sapply(hr[names(hv)], mean); hs <- sapply(hr[names(hv)], sd)
hce <- conditional_effects(h_fit, effects = paste0(names(hv), "_s"), re_formula = NA)
me <- map(names(hv), function(v) {
  d <- hce[[paste0(v, "_s")]] |> mutate(x = .data[[paste0(v, "_s")]] * hs[v] + hm[v])
  ob <- hr |> mutate(x = .data[[v]])
  if (v == "dist2water") { d$x <- d$x / 1000; ob$x <- ob$x / 1000 }
  ggplot(d, aes(x, estimate__)) + geom_point(data = ob, aes(x, area), colour = "grey40", size = 0.8, alpha = 0.7) +
    geom_ribbon(aes(ymin = lower__, ymax = upper__), fill = "steelblue", alpha = 0.3) + geom_line(colour = "steelblue4") +
    scale_y_log10() + labs(x = hv[v], y = "Home-range area (km²)")
})
fig26 <- (f26a | f26b | f26c) / wrap_plots(me, nrow = 1) + tags
save_fig(fig26, "Figure_26", 180, 140)

################################################################################
### Appendices 1, 3, 4, 5, 6
################################################################################
msg("appendices")
stat <- c(crop(rast("rasters_mana10/dist2pop_rsf.tif"), ext_map) / 1000, crop(rast("rasters_mana10/dist2water_rsf.tif"), ext_map) / 1000,
          crop(rast("rasters_mana10/tree_prop_rsf.tif"), ext_map), crop(rast("rasters_mana10/shrub_prop_rsf.tif"), ext_map))
lab1 <- c("Distance to settlements (km)", "Distance to water (km)", "Tree-cover proportion", "Shrub-cover proportion")
app1 <- map(1:4, function(k) map_theme(ggplot() + geom_spatraster(data = stat[[k]]) +
                                         scale_fill_viridis_c(NULL, na.value = "transparent") + labs(title = lab1[k])))
save_fig(wrap_plots(app1, ncol = 2) + tags, "Appendix_1", 180, 125)

ndvi_ts <- tibble(date = as_date(time(ndvi)), ndvi = global(crop(mask(ndvi, vect(st_transform(study, crs(ndvi)))), ext(vect(study))), "mean", na.rm = TRUE)[, 1]) |>
  mutate(grp = cumsum(c(1, diff(date) > 32)))
app3 <- ggplot(ndvi_ts, aes(date, ndvi, group = grp)) + geom_line() + geom_point(size = 0.6) +
  labs(x = "Composite mid-date", y = "Mean NDVI within the study area") + scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(app3, "Appendix_3", 180, 80)

av <- read_csv("processed_data_mana10/Session_5/dat_presabs_covars.csv", show_col_types = FALSE) |>
  mutate(month = factor(month.abb[month(date)], month.abb))
app4 <- ggplot() + geom_point(data = av |> filter(obs == 0) |> slice_sample(n = 40000), aes(x, y), colour = "grey70", size = 0.05) +
  geom_point(data = av |> filter(obs == 1), aes(x, y), colour = "black", size = 0.05) + facet_wrap(~ month, ncol = 4) +
  coord_equal() + scale_x_continuous(labels = function(b) b / 1000) + scale_y_continuous(labels = function(b) b / 1000) +
  labs(x = "Easting (km, UTM 35S)", y = "Northing (km)") + theme(axis.text = element_text(size = 5))
save_fig(app4, "Appendix_4", 180, 145)

rsf_gam <- readRDS(file.path(FIT, "rsf_gam.rds"))
sm <- smooth_estimates(rsf_gam) |> add_confint() |>
  pivot_longer(any_of(paste0(covs, "_s")), names_to = "cov", values_to = "x", values_drop_na = TRUE)
app5b <- ggplot(sm, aes(x, .estimate)) + geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "grey70", alpha = 0.6) +
  geom_line() + facet_wrap(~ factor(cov, paste0(covs, "_s"), paste(sub(" \\(km\\)", "", cov_lab), "\n(standardised)")),
                           scales = "free", nrow = 1, strip.position = "bottom") +
  labs(x = NULL, y = "Partial effect (log odds)") + theme(strip.placement = "outside", strip.background = element_blank())
app5 <- wrap_elements(full = appraise(rsf_gam, n_simulate = 0)) / app5b + plot_layout(heights = c(2, 1)) + tags
save_fig(app5, "Appendix_5", 180, 200)
rm(rsf_gam); gc()

pr1 <- readRDS(file.path(FIT, "brms_prior_flat.rds"))
a6t <- theme_bw(base_size = 9) + theme(legend.position = "none", plot.tag = element_text(face = "bold"))
a6a <- pp_check(pr1, type = "stat", stat = function(y) log10(max(y)), ndraws = 100, binwidth = 1) +
  labs(x = "Maximum simulated step length (log10 m)", y = "Count") + a6t
a6b <- pp_check(pr1, type = "stat", stat = function(y) log10(median(y)), ndraws = 100, binwidth = 0.5) +
  labs(x = "Median simulated step length (log10 m)", y = "Count") + a6t
a6c <- ggplot(tibble(b = seq(-15, 15, 0.05)) |> mutate(`Wide: N(0, 5)` = dnorm(b, 0, 5), `Regularising: N(0, 0.5)` = dnorm(b, 0, 0.5)) |>
                pivot_longer(-b), aes(b, value, colour = name)) + geom_line() + labs(x = "Coefficient value (β)", y = "Prior density", colour = NULL) +
  theme(legend.position = "top")
save_fig((a6a | a6b) / a6c + tags, "Appendix_6", 180, 130)
msg("done")
