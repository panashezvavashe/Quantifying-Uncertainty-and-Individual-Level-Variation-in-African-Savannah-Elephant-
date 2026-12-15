
### Prepare Mana elephant data: 10 herds (all except 4557) + ERA5-Land air temperature ###

# Creates raw_data/ten_herds_no4557.csv from raw_data/all_elephants_combined.csv:
#  - keeps all 11 collared elephants EXCEPT 4557 (excluded from all analyses), sorted by elephant and time
#  - adds 'temperature_c': hourly 2 m air temperature from ERA5-Land (~9 km grid), downloaded free from
#    Open-Meteo (https://open-meteo.com, no account needed) and interpolated to the time of each GPS fix.
#    The collars have no temperature sensor, so this replaces the collar temperature used in the course data
#    (collar sensors read warmer than air because of sun and body heat; ERA5-Land is shade air temperature).
# Timestamps are Zimbabwe local time (Africa/Harare, UTC+2, no daylight saving).
# Downloaded temperature series are cached in raw_data/era5land_cache/, so re-running does not download again.
#
# NOTE: you do NOT need to run this script to use the workflow - its output
# (raw_data/ten_herds_no4557.csv) is already included. It is provided to document how that file
# was made; re-running it requires the full collar file raw_data/all_elephants_combined.csv (not included).

library(tidyverse)
library(jsonlite)

excluded_ids <- c(4557)  #elephant 4557 is removed from all analyses
tz_local <- "Africa/Harare"
cache_dir <- "raw_data/era5land_cache"
dir.create(cache_dir, showWarnings = FALSE)


#################################
#### Subset to 10 herds (drop 4557) ####
#################################

dat <- read_csv("raw_data/all_elephants_combined.csv", show_col_types = FALSE) |>
  filter(!elephant_id %in% excluded_ids) |>
  mutate(ts = lubridate::mdy_hm(timestamp, tz = tz_local)) |>  #e.g. "1/30/2022 5:41" (month/day/year)
  arrange(elephant_id, ts)

stopifnot(!anyNA(dat$ts), !4557 %in% dat$elephant_id)
table(dat$elephant_id)


##################################################
#### Download ERA5-Land hourly air temperature ####
##################################################

# One request per 0.1-degree ERA5-Land grid cell visited, covering only the dates that cell was visited
dat <- dat |>
  mutate(cell_lat = round(latitude, 1),
         cell_lon = round(longitude, 1))

cells <- dat |>
  group_by(cell_lat, cell_lon) |>
  summarise(start = as.Date(min(ts), tz = tz_local) - 1,
            end = as.Date(max(ts), tz = tz_local) + 1,
            .groups = "drop")
nrow(cells)  #47 cells

get_cell <- function(lat, lon, start, end) {
  cache_file <- file.path(cache_dir, sprintf("cell_%.1f_%.1f.csv", lat, lon))
  if (file.exists(cache_file)) {  #reuse a cached cell only if it covers the dates needed (cache was made for 3 herds)
    cached <- read_csv(cache_file, col_types = cols(time = col_character(), .default = col_double()))
    rng <- as.Date(substr(range(cached$time), 1, 10))
    if (rng[1] <= start && rng[2] >= end) return(cached)
    start <- min(start, rng[1]); end <- max(end, rng[2])
  }

  url <- paste0("https://archive-api.open-meteo.com/v1/archive",
                "?latitude=", lat, "&longitude=", lon,
                "&start_date=", start, "&end_date=", end,
                "&hourly=temperature_2m&models=era5_land",
                "&timezone=", URLencode(tz_local, reserved = TRUE))

  for (attempt in 1:40) {  #retry (up to ~80 min, covers hourly rate limits): unstable connection or rate limit (free use: 600 weighted calls/min)
    res <- tryCatch(fromJSON(url), error = function(e) e)
    if (!inherits(res, "error")) break
    message("Cell ", lat, ", ", lon, " attempt ", attempt, " failed: ", conditionMessage(res))
    Sys.sleep(120)
  }
  if (inherits(res, "error")) stop(res)

  out <- tibble(cell_lat = lat, cell_lon = lon,
                time = as.character(res$hourly$time),
                temperature_c = res$hourly$temperature_2m)
  write_csv(out, cache_file)

  # Pace requests: a request for more than 2 weeks counts as several calls
  Sys.sleep(ceiling(as.numeric(end - start) / 14) / 8)
  out
}

era5 <- pmap(cells, \(cell_lat, cell_lon, start, end) {
  message("ERA5-Land cell ", cell_lat, ", ", cell_lon, " (", start, " to ", end, ")")
  get_cell(cell_lat, cell_lon, start, end)
}) |>
  bind_rows() |>
  mutate(time = as.POSIXct(time, format = "%Y-%m-%dT%H:%M", tz = tz_local))


##########################################################
#### Interpolate hourly temperature to each GPS fix ####
##########################################################

dat <- dat |>
  group_by(cell_lat, cell_lon) |>
  group_modify(\(d, key) {
    e <- era5 |> filter(cell_lat == key$cell_lat, cell_lon == key$cell_lon, !is.na(temperature_c))
    d$temperature_c <- round(approx(as.numeric(e$time), e$temperature_c, xout = as.numeric(d$ts))$y, 1)
    d
  }) |>
  ungroup() |>
  arrange(elephant_id, ts)

summary(dat$temperature_c)
sum(is.na(dat$temperature_c))  #should be 0

# Quick check: daily and seasonal cycle
ggplot(dat, aes(lubridate::hour(ts), temperature_c, color = factor(lubridate::month(ts)))) +
  geom_jitter(alpha = 0.05, width = 0.3) +
  labs(x = "Hour (local time)", y = "ERA5-Land air temperature (°C)", color = "Month") +
  theme_bw()


################
#### Export ####
################

dat |>
  select(-ts, -cell_lat, -cell_lon) |>
  write_csv("raw_data/ten_herds_no4557.csv")
