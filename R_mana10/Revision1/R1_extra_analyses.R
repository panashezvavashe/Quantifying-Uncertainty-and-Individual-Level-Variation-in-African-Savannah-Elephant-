### Revision 1: additional analyses requested by Reviewer 1 ###
# A. RSF availability sensitivity: individual 95% MCP availability instead of the population bounding box (+0.5 deg)
# B. Agreement between observed and iSSF-simulated utilisation distributions (Bhattacharyya affinity, volume of
#    intersection), using the saved simulated UD (no re-simulation)
# C. Bayesian step-length model refitted on steps of 3 h +/- 15 min only (no steps spanning gaps)
# Run from the project root:  Rscript R_mana10/Revision1/R1_extra_analyses.R
# Outputs: results_mana10/Revision1/  (tables as CSV, a log, figures)

suppressMessages({
  library(tidyverse); library(sf); library(terra); library(glmmTMB); library(mgcv); library(brms)
})
options(mc.cores = 3)  # laptop: keep at most 3 cores busy
set.seed(2026)
out <- "results_mana10/Revision1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

dat <- read_csv("processed_data_mana10/Session_5/dat_presabs_covars.csv", show_col_types = FALSE) |>
  mutate(id = as.character(id))
used <- dat |> filter(obs == 1) |> drop_na(dist2pop, dist2water, ndvi)

################################################################################
### A. Availability sensitivity (individual 95% MCP)
################################################################################
msg("A. building individual 95% MCP availability")
dist2pop <- rast("rasters_mana10/dist2pop_rsf.tif")
dist2water <- rast("rasters_mana10/dist2water_rsf.tif")
ndvi <- rast("rasters_mana10/ndvi_rsf.nc")
ndvi_dates <- as_date(time(ndvi))

mcp95 <- function(d) {  # 95% MCP: hull of the 95% of fixes closest to the centroid (as in amt::hr_mcp)
  p <- st_as_sf(d, coords = c("x", "y"), crs = 32735)
  cen <- st_centroid(st_union(p))
  keep <- p[rank(as.numeric(st_distance(p, cen))) <= ceiling(0.95 * nrow(p)), ]
  st_convex_hull(st_union(keep))
}
avail <- used |> group_split(id) |> map_dfr(function(d) {
  poly <- mcp95(d)
  pts <- st_sample(poly, size = 10 * nrow(d), type = "random") |> st_coordinates()
  tibble(id = d$id[1], date = sample(d$date, nrow(pts), replace = TRUE), x = pts[, 1], y = pts[, 2], obs = 0,
         mcp_km2 = as.numeric(st_area(poly)) / 1e6)
})
mcp_area <- avail |> distinct(id, mcp_km2)
write_csv(mcp_area, file.path(out, "A_mcp95_areas.csv"))
avail <- avail |> select(-mcp_km2)
avail$dist2pop <- extract(dist2pop, as.matrix(avail[, c("x", "y")]))[[1]]
avail$dist2water <- extract(dist2water, as.matrix(avail[, c("x", "y")]))[[1]]
idx <- sapply(as_date(avail$date), function(d) which.min(abs(ndvi_dates - d)))
avail$ndvi <- NA_real_
for (i in unique(idx)) {
  k <- which(idx == i)
  avail$ndvi[k] <- extract(ndvi[[i]], as.matrix(avail[k, c("x", "y")]))[[1]]
}
dat_mcp <- bind_rows(used |> select(id, date, x, y, obs, dist2pop, dist2water, ndvi), avail) |>
  drop_na(dist2pop, dist2water, ndvi)
msg("A. used", sum(dat_mcp$obs == 1), "available", sum(dat_mcp$obs == 0))

sc <- dat_mcp |> summarise(across(c(dist2pop, dist2water, ndvi), list(mean = mean, sd = sd)))
write_csv(sc, file.path(out, "A_scaling_mcp.csv"))
dat_mcp <- dat_mcp |>
  mutate(across(c(dist2pop, dist2water, ndvi), ~ c(scale(.x)), .names = "{.col}_s"),
         wts = if_else(obs == 1, 1, 5000))

# used vs available quantiles under both designs
q <- function(d, lab) d |> mutate(set = if_else(obs == 1, "used", "available")) |>
  group_by(set) |> summarise(across(c(dist2water, dist2pop, ndvi), list(q50 = median, q95 = ~ quantile(.x, 0.95),
                                                                       max = max))) |> mutate(design = lab)
orig_complete <- dat |> drop_na(dist2pop, dist2water, ndvi)
write_csv(bind_rows(q(orig_complete, "bounding box + 0.5 deg"), q(dat_mcp, "individual 95% MCP")),
          file.path(out, "A_used_available_quantiles.csv"))

msg("A. fitting GLM")
glm_mcp <- glm(obs ~ dist2pop_s + dist2water_s + ndvi_s, data = dat_mcp, family = binomial(), weights = wts)
msg("A. fitting mixed RSF (glmmTMB)")
tmp <- glmmTMB(obs ~ dist2pop_s + dist2water_s + ndvi_s + (1 | id) + (0 + dist2pop_s | id) +
                 (0 + dist2water_s | id) + (0 + ndvi_s | id),
               family = binomial(), data = dat_mcp, doFit = FALSE, weights = wts)
tmp$parameters$theta[1] <- log(1e3)
tmp$mapArg <- list(theta = factor(c(NA, 1:3)))
mix_mcp <- fitTMB(tmp)
msg("A. fitting GAM (k = 5)")
gam_mcp <- gam(obs ~ s(dist2pop_s, k = 5, bs = "cr") + s(dist2water_s, k = 5, bs = "cr") + s(ndvi_s, k = 5, bs = "cr"),
               data = dat_mcp, family = binomial(), weights = wts, method = "REML")

sink(file.path(out, "A_model_summaries.txt"))
print(summary(glm_mcp)); print(summary(mix_mcp)); print(summary(gam_mcp))
sink()

# coefficients per SD and per physical unit (10 km, 0.1 NDVI), original vs MCP design
unit <- c(dist2pop_s = 10000, dist2water_s = 10000, ndvi_s = 0.1)
sd_orig <- c(dist2pop_s = sd(orig_complete$dist2pop), dist2water_s = sd(orig_complete$dist2water),
             ndvi_s = sd(orig_complete$ndvi))
sd_mcp <- c(dist2pop_s = sc$dist2pop_sd, dist2water_s = sc$dist2water_sd, ndvi_s = sc$ndvi_sd)
orig <- tribble(~term, ~model, ~beta, ~se,  # from results_mana10/Session_5/02_Fit RSFs/console_log.txt
  "dist2pop_s", "GLM", 0.540707, 0.003327, "dist2water_s", "GLM", -1.116793, 0.007243, "ndvi_s", "GLM", 0.046672, 0.003723,
  "dist2pop_s", "Mixed", 0.450733, 0.194733, "dist2water_s", "Mixed", -3.822004, 1.162533, "ndvi_s", "Mixed", 0.186786, 0.048490) |>
  mutate(design = "bounding box + 0.5 deg", sd_cov = sd_orig[term])
new <- bind_rows(
  broom::tidy(glm_mcp) |> filter(term != "(Intercept)") |> transmute(term, model = "GLM", beta = estimate, se = std.error),
  as.data.frame(summary(mix_mcp)$coefficients$cond)[-1, 1:2] |> rownames_to_column("term") |>
    transmute(term, model = "Mixed", beta = Estimate, se = `Std. Error`)) |>
  mutate(design = "individual 95% MCP", sd_cov = sd_mcp[term])
coefs <- bind_rows(orig, new) |>
  mutate(rss_per_sd = exp(beta), lo = exp(beta - 1.96 * se), hi = exp(beta + 1.96 * se),
         rss_per_unit = exp(beta / sd_cov * unit[term]),
         unit = c(dist2pop_s = "10 km", dist2water_s = "10 km", ndvi_s = "0.1 NDVI")[term])
write_csv(coefs, file.path(out, "A_coefficients_comparison.csv"))
re_sd <- tibble(term = c("dist2pop_s", "dist2water_s", "ndvi_s"),
                sd_bbox = c(0.6155, 3.6750, 0.1519),  # from the original log
                sd_mcp = sqrt(unlist(VarCorr(mix_mcp)$cond[2:4])))
write_csv(re_sd, file.path(out, "A_between_individual_sd.csv"))
indiv <- coef(mix_mcp)$cond$id[, -1] |> exp() |> rownames_to_column("id")
write_csv(indiv, file.path(out, "A_individual_rss_per_sd_mcp.csv"))
gam_edf <- summary(gam_mcp)$s.table |> as.data.frame() |> rownames_to_column("smooth")
gam_rng <- map_dfr(c("dist2pop_s", "dist2water_s", "ndvi_s"), function(v) {
  nd <- tibble(dist2pop_s = 0, dist2water_s = 0, ndvi_s = 0)[rep(1, 200), ]
  nd[[v]] <- seq(min(dat_mcp[[v]]), max(dat_mcp[[v]]), length.out = 200)
  lp <- as.numeric(predict(gam_mcp, nd, type = "link"))
  ref <- as.numeric(predict(gam_mcp, tibble(dist2pop_s = 0, dist2water_s = 0, ndvi_s = 0), type = "link"))
  tibble(smooth = v, min_log_rss = min(lp - ref), max_log_rss = max(lp - ref))
})
write_csv(left_join(gam_edf, gam_rng |> mutate(smooth = paste0("s(", smooth, ")")), by = "smooth"),
          file.path(out, "A_gam_edf_and_range.csv"))
print(coefs); print(re_sd); print(indiv); print(gam_edf); print(gam_rng)
rm(gam_mcp, mix_mcp, tmp); gc()

################################################################################
### B. Observed vs simulated utilisation distribution
################################################################################
msg("B. UD overlap")
ud_sim <- rast("processed_data_mana10/Session_5/iSSF_UD_200steps.tif")  # km grid, sums to 1
reg <- read_csv("processed_data_mana10/Session_3/regularized_tracks.csv", show_col_types = FALSE) |>
  arrange(id_orig, date)
ud_from <- function(xy) {
  r <- rasterize(as.matrix(xy), ud_sim, fun = "count", background = 0)
  r / global(r, "sum", na.rm = TRUE)[1, 1]
}
overlap <- function(p, q) {
  v <- na.omit(cbind(values(p), values(q)))
  c(BA = sum(sqrt(v[, 1] * v[, 2])), VI = sum(pmin(v[, 1], v[, 2])))
}
ud_obs_all <- ud_from(reg[, c("x", "y")])
first200 <- reg |> group_by(id_orig) |> slice(1:201) |> ungroup()
ud_obs_200 <- ud_from(first200[, c("x", "y")])
ud_unif <- ud_sim; values(ud_unif) <- 1 / ncell(ud_unif)
B <- bind_rows(
  c(comparison = "simulated vs observed (all regularised locations)", overlap(ud_sim, ud_obs_all)),
  c(comparison = "simulated vs observed (first 200 steps per elephant, same duration as simulation)",
    overlap(ud_sim, ud_obs_200)),
  c(comparison = "uniform (null) vs observed (all locations)", overlap(ud_unif, ud_obs_all)),
  c(comparison = "uniform (null) vs observed (first 200 steps)", overlap(ud_unif, ud_obs_200)),
  c(comparison = "observed first 200 steps vs observed all", overlap(ud_obs_200, ud_obs_all)))
write_csv(B, file.path(out, "B_ud_overlap.csv"))
print(B)

################################################################################
### C. Step-length model on 3-h steps only
################################################################################
msg("C. step-length model on 3 h +/- 15 min steps")
steps <- used |> arrange(id, date) |> group_by(id) |>
  mutate(dt_h = as.numeric(difftime(lead(date), date, units = "hours")),
         step = sqrt((lead(x) - x)^2 + (lead(y) - y)^2)) |> ungroup() |>
  filter(!is.na(step))
dt_summary <- steps |> summarise(n_all = n(), n_3h = sum(abs(dt_h - 3) <= 0.25 & step > 0),
                                 prop_3h = mean(abs(dt_h - 3) <= 0.25), max_step_all = max(step))
steps3 <- steps |> filter(abs(dt_h - 3) <= 0.25, step > 0) |>
  mutate(across(c(dist2pop, dist2water, ndvi), ~ c(scale(.x)), .names = "{.col}_s"))
dt_summary$max_step_3h <- max(steps3$step)
dt_by_id <- steps |> group_by(id) |> summarise(n_steps = n(), n_3h = sum(abs(dt_h - 3) <= 0.25 & step > 0))
write_csv(dt_summary, file.path(out, "C_step_filter_summary.csv"))
write_csv(dt_by_id, file.path(out, "C_steps_by_elephant.csv"))
reg_priors <- c(prior(normal(6, 1), class = "Intercept"), prior(normal(0, 0.5), class = "b"),
                prior(gamma(2, 0.1), class = "shape"))
fit3 <- brm(step ~ ndvi_s + dist2pop_s + dist2water_s, data = steps3, family = Gamma(link = "log"),
            prior = reg_priors, chains = 4, cores = 3, iter = 2000, warmup = 1000, seed = 2026, refresh = 0)
sink(file.path(out, "C_brms_3h_summary.txt")); print(summary(fit3)); sink()
s3 <- summary(fit3)
C <- bind_rows(as.data.frame(s3$fixed) |> rownames_to_column("parameter"),
               as.data.frame(s3$spec_pars) |> rownames_to_column("parameter"))
write_csv(C, file.path(out, "C_brms_3h_estimates.csv"))
print(dt_summary); print(C)
png(file.path(out, "C_ppc_3h.png"), width = 1600, height = 1000, res = 200)
print(pp_check(fit3, ndraws = 100) + scale_x_log10())
dev.off()
msg("done")
