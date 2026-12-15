source("R_mana10/palette_fix.R")  #10 herds: palettes with enough visible colours (see file)

### Clean and explore data ###


##################################################
#### Install all packages used in Sessions 1-6 ####
##################################################

# Run this once, in a fresh R session (RStudio: Session > Restart R), BEFORE loading any packages:
# on Windows a package that is already loaded cannot be updated.
# Only missing or too-old packages are installed, so re-running it later is quick.
# Needs Rtools on Windows (https://cran.r-project.org/bin/windows/Rtools/) for {momentuHMM}.
install_course_packages <- TRUE

if (install_course_packages) local({
  options(timeout = 1800)  #allow long downloads on slow connections
  cran <- "https://cloud.r-project.org"
  bin <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")

  # Installed (and at least version 'min')? Checked without loading the package
  have <- function(p, min = NULL) {
    nzchar(system.file(package = p)) && (is.null(min) || packageVersion(p) >= min)
  }
  install_missing <- function(pkgs, repos = cran, type = bin, min = NULL, ...) {
    todo <- pkgs[!vapply(pkgs, have, logical(1), min = min)]
    for (attempt in 1:3) {  #retry: downloads can fail on unstable connections
      if (!length(todo)) break
      install.packages(todo, repos = repos, type = type, ...)
      todo <- todo[!vapply(todo, have, logical(1), min = min)]
    }
    if (length(todo)) warning("Could not install: ", paste(todo, collapse = ", "), call. = FALSE)
  }

  # CRAN packages
  install_missing(c(
    "tidyverse", "readxl", "lubridate", "units", "broom", "plotly", "htmlwidgets", "scico", "viridis",
    "RColorBrewer", "MetBrewer", "patchwork", "ggforce", "ggridges", "tictoc", "progressr", "remotes",
    "future", "future.apply", "furrr",
    "sf", "terra", "raster", "tidyterra", "exactextractr", "rnaturalearth", "rnaturalearthdata",
    "elevatr", "slippymath", "osmdata", "rstac", "rsi", "ncdf4",
    "amt", "bayesmove", "move", "ctmm", "crawl", "mgcv", "gratia", "glmmTMB", "reformulas",
    "brms", "bayesplot", "tidybayes", "inlabru", "fmesher", "sn"
  ))
  install_missing("rlang", min = "1.3.0")  #{osmdata} needs rlang >= 1.3.0

  # High-resolution country borders (used by ne_countries(scale = 10))
  install_missing("rnaturalearthhires", repos = c("https://ropensci.r-universe.dev", cran), type = getOption("pkgType"))

  # {aniMotum} (Session 3) from its developer's repository
  install_missing("aniMotum", repos = c("https://ianjonsen.r-universe.dev", cran), type = getOption("pkgType"))

  # {INLA} (Session 6) is not on CRAN
  install_missing("INLA", repos = c(INLA = "https://inla.r-inla-download.org/R/stable", CRAN = cran),
                  type = getOption("pkgType"), dependencies = TRUE)

  # {rstan} >= 2.36 is needed to compile {brms} models under R >= 4.6 (older versions fail with
  # "invalid connection"); newer builds come from the Stan team's repository
  install_missing(c("StanHeaders", "rstan"), repos = c("https://stan-dev.r-universe.dev", cran),
                  type = getOption("pkgType"), min = "2.36")

  # {momentuHMM} development version (Session 3): needed for fitHMM(optMethod = "TMB")
  if (!have("momentuHMM", min = "2.0.0")) {
    remotes::install_github("bmcclintock/momentuHMM@develop", upgrade = "never")
  }

  # Optional extras (not needed for the scripts to run):
  # pak::pak("brooke-watson/BRRR")          #sound when long code finishes
  # pak::pak("ctmm-initiative/ctmmweb")     #Shiny app for {ctmm}

  message("Package check finished. If anything was installed or updated, restart R before continuing.")
})




library(tidyverse)
library(readxl)
library(plotly)
library(bayesmove)
# install.packages("rnaturalearthhires", repos = "https://ropensci.r-universe.dev", type = "source")
library(rnaturalearth)
library(sf)
library(scico)


# Create the folders that all sessions write their outputs to (if they do not exist yet)
for (d in c(paste0("processed_data_mana10/Session_", 1:6), "rasters_mana10")) dir.create(d, recursive = TRUE, showWarnings = FALSE)


###################
#### Load data ####
###################

#Mana Pools elephants 3905, 4556 and 4559 (created by R_mana10/00_Prepare Mana elephant data.R)
dat <- read_csv("raw_data/ten_herds_no4557.csv")

# Explore data summaries
glimpse(dat)
summary(dat)
n_distinct(dat$elephant_id)

## Structure of dataset ##
#elephant_id: numeric animal ID (assigned to tag)
#timestamp: date and time of each relocation, Zimbabwe local time (text, month/day/year hour:minute)
#latitude: latitude of relocation
#longitude: longitude of relocation
#gps_error_m: estimated location error (m)
#speed_km_h, speed_m_hr: speed reported by the collar
#x_utm, y_utm: coordinates in UTM Zone 36S (we recalculate these in UTM Zone 35S, the correct zone, later)
#gap_hours: hours since the previous fix
#temperature_c: ERA5-Land 2 m air temperature (°C) at the time and place of the fix
#  (the collars have no temperature sensor; see R_mana10/00_Prepare Mana elephant data.R)


# Inspect columns of pertinent variables
table(dat$elephant_id, useNA = "ifany")

#Now, we'll need to make 'better' column names and convert the timestamp to a date-time



###########################################################
#### Rename columns, parse timestamps, and sort by date ####
###########################################################

#Timestamps are Zimbabwe local time. They are stored as clock time labelled 'UTC' (as in the course data),
#so that hour(date) gives local hours in all later scripts (e.g., time-of-day effects in Session 3)
dat2 <- dat |>
  transmute(id = elephant_id,
            date = mdy_hm(timestamp, tz = "UTC"),  #e.g. "1/30/2022 5:41"
            lon = longitude,
            lat = latitude,
            temp = temperature_c) |>
  arrange(id, date)  #make sure data is properly sorted



#########################################
#### Check for and remove duplicates ####
#########################################

# Check for any duplicate records
dat2 |> 
  group_by(id, date) |>  #define groups as a timestamp per ID
  filter(n() > 1) |>  #only keep records where >1 occur (i.e., duplicates)
  ungroup()
#none in the Mana data (the step is kept so the workflow also works for data with duplicates)

# Remove duplicate records
dat3 <- dat2 |>
  group_by(id, date) |>
  distinct(date, .keep_all = TRUE) |>  #only keep one copy for each timestamp per ID
  ungroup()



###########################################################
#### Remove fixes after a collar stopped moving (3905) ####
###########################################################

#From 2023-08-09 the collar of ID 3905 barely moves: ~0.3-0.4 km/day in 40-90 m 'steps' (GPS noise),
#vs. 3-14 km/day in all earlier months. On 2023-08-08 it made one 27 km jump, and the last two fixes
#(2024-02-14) jump 12 km and 63 km (collar likely recovered and transported). This points to a dropped
#collar or a mortality, so these ~1,200 fixes are not elephant movement and are removed.
dat3 |>
  filter(id == 3905) |>
  mutate(day = as_date(date),
         step_m = sqrt((lon - lag(lon))^2 + (lat - lag(lat))^2) * 111000) |>  #rough distance in m
  summarize(.by = day, km_per_day = sum(step_m, na.rm = TRUE) / 1000) |>
  ggplot(aes(day, km_per_day)) +
  geom_line() +
  geom_vline(xintercept = as_date("2023-08-08"), color = "red", linetype = "dashed") +
  labs(x = "Date", y = "Distance moved per day (km)", title = "ID 3905: collar stops moving on 2023-08-08") +
  theme_bw()

dat3 <- dat3 |>
  filter(!(id == 3905 & date >= as_datetime("2023-08-08 00:00:00")))



#############################################
#### Check basic summary stats on tracks ####
#############################################

dat3 |> 
  summarize(.by = id,
            start = first(date),
            end = last(date),
            n = n(),
            median_dt = round(median(difftime(dat2$date, lag(dat2$date), units = "hours"),
                               na.rm = TRUE), 2),
            min_temp = min(temp, na.rm = TRUE),
            max_temp = max(temp, na.rm = TRUE)) |> 
  mutate(days = round(end - start, 1),
         .after = end)



########################################################
#### Visualize tracks to determine if any anomalies ####
########################################################

# Change 'id' to character so treated as discrete values (not continuous)
dat3$id <- as.character(dat3$id)

ggplot(dat3, aes(lon, lat, color = id)) +
  geom_path(aes(group = id), linewidth = 0.25) +
  scale_color_brewer(palette = "Set1") +
  theme_bw() +
  coord_equal()
#no visible outliers


# Let's add some land layers to give better context
africa <- ne_countries(scale = 10, continent = c("Africa"), returnclass = "sf")

ggplot() +
  geom_sf(data = africa) +
  geom_path(data = dat3, aes(lon, lat, group = id, color = id), linewidth = 0.25) +
  scale_color_brewer(palette = "Set1") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = c(min(dat3$lon) - 1, max(dat3$lon) + 1),
           ylim = c(min(dat3$lat) - 1, max(dat3$lat) + 1))


# Let's make this map interactive so we can see a little better
plotly::ggplotly(
  ggplot() +
    geom_sf(data = africa) +
    geom_path(data = dat3, aes(lon, lat, group = id, color = id,
                               text = paste(  #create custom tooltip on hover
                                 "ID:", id,
                                 "\nLon:", lon,
                                 "\nLat", lat,
                                 "\nDate:", date)),
              linewidth = 0.25) +
    scale_color_brewer(palette = "Set1") +
    theme_bw() +
    theme(panel.grid = element_blank()) +
    coord_sf(xlim = c(min(dat3$lon) - 1, max(dat3$lon) + 1),
             ylim = c(min(dat3$lat) - 1, max(dat3$lat) + 1)),
  tooltip = "text"
)
#there appear to be some limitations to movement (e.g., fences)


# Let's use a Shiny app from {bayesmove} to explore a little further
dat3 |>
  rename(x = lon, y = lat) |>
  bayesmove::shiny_tracks(epsg = 4326)



################################################
#### Explore how locations change over time ####
################################################

# Inspect time series plots of lat and long
dat3 |> 
  pivot_longer(cols = c(lon, lat), names_to = "coords", values_to = "values") |> 
  
  ggplot() +
  geom_line(aes(date, values, color = id)) +
  scale_color_brewer(palette = "Set1") +
  theme_bw() +
  facet_grid(coords ~ id, scales = "free")





############################################
#### Explore temperature data over time ####
############################################

# By date
dat3 |> 
  
  ggplot() +
  geom_point(aes(date, temp, color = temp), alpha = 0.05) +
  scale_color_viridis_c(option = "inferno") +
  labs(x = "Date", y = "Air temperature (°C, ERA5-Land)") +
  theme_bw(base_size = 14) +
  facet_wrap(~id, ncol = 1)


# By hour
dat3 |> 
  
  ggplot() +
  geom_point(aes(hour(date), temp, color = month(date)), alpha = 0.05) +
  scico::scale_color_scico("Month", palette = "romaO") +  #circular palette
  labs(x = "Hour (local time)", y = "Air temperature (°C, ERA5-Land)") +
  theme_bw(base_size = 14) +
  facet_wrap(~id, ncol = 1)




#############################
#### Export cleaned data ####
#############################

write_csv(dat3, "processed_data_mana10/Session_1/cleaned_tracks.csv")
