# Run every course script in order (each in a fresh R session) and write a summary.
# Usage (from project root):  Rscript _runner/run_all.R  [optional: Session_3 ...]
# For the Mana copy of the scripts:  RUNNER_SCRIPTS_DIR=R_mana RUNNER_SUFFIX=_mana Rscript _runner/run_all.R

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), ".."))
setwd(root)
rscript <- file.path(R.home("bin"), "Rscript.exe")
Sys.unsetenv(c("PROJ_LIB", "PROJ_DATA", "GDAL_DATA"))  #see note in run_one.R

src <- Sys.getenv("RUNNER_SCRIPTS_DIR", "R")
sfx <- Sys.getenv("RUNNER_SUFFIX")
res_root <- paste0("results", sfx)

sessions <- commandArgs(trailingOnly = TRUE)
if (!length(sessions)) sessions <- sort(list.dirs(src, recursive = FALSE, full.names = FALSE))

for (s in sessions) {
  for (sc in sort(list.files(file.path(src, s), pattern = "\\.R$", full.names = TRUE))) {
    cat(format(Sys.time(), "%H:%M:%S"), "Running", sc, "\n")
    t0 <- Sys.time()
    system2(rscript, c("_runner/run_one.R", shQuote(sc)), stdout = FALSE, stderr = FALSE)
    stf <- file.path(res_root, s, tools::file_path_sans_ext(basename(sc)), ".status")
    n_err <- if (file.exists(stf)) readLines(stf)[2] else "NA (runner crashed)"
    cat("   done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min | errors:", n_err, "\n")
    # Optional cool-down pause between scripts so the laptop does not overheat (RUNNER_COOLDOWN_SEC)
    cool <- as.numeric(Sys.getenv("RUNNER_COOLDOWN_SEC", "0"))
    if (cool > 0) Sys.sleep(cool)

    # Course data only: Session 3 outputs are also supplied in raw_data; use them if the script didn't produce them
    if (src == "R" && grepl("Session_3/01_", sc)) for (f in c("regularized_tracks.csv", "track_bursts.csv")) {
      dest <- file.path("processed_data/Session_3", f)
      if (!file.exists(dest)) file.copy(file.path("raw_data", f), dest)
    }
  }
}

# Summary table
st <- list.files(res_root, pattern = "^\\.status$", recursive = TRUE, full.names = TRUE, all.files = TRUE)
summ <- do.call(rbind, lapply(st, function(f) {
  x <- readLines(f)
  data.frame(script = x[1], errors = as.integer(x[2]), figures = as.integer(x[3]),
             interactive = as.integer(x[4]), data_outputs = as.integer(x[5]))
}))
summ <- summ[order(summ$script), ]
write.csv(summ, file.path(res_root, "run_summary.csv"), row.names = FALSE)
print(summ)
