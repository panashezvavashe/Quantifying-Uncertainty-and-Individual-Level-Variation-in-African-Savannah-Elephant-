# Run a single course script and collect its results into
#   results/<Session>/<script name>/
# Usage (from project root):  Rscript _runner/run_one.R "R/Session_2/01_KDE.R"

# PostgreSQL/PostGIS sets PROJ_LIB/GDAL_DATA to an old PROJ database, which breaks
# CRS handling in sf/terra -> use the databases bundled with the R packages instead
Sys.unsetenv(c("PROJ_LIB", "PROJ_DATA", "GDAL_DATA"))
# Slow/unreliable connection: allow long downloads (R and GDAL/curl)
options(timeout = 1800)
Sys.setenv(GDAL_HTTP_TIMEOUT = "600", GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "10")

args <- commandArgs(trailingOnly = TRUE)
script <- args[1]
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), ".."))
setwd(root)

local({
# Folder names can be switched for a second data set (e.g. RUNNER_SUFFIX=_mana -> results_mana, processed_data_mana, rasters_mana)
sfx <- Sys.getenv("RUNNER_SUFFIX")
res_root <- paste0("results", sfx); pd_root <- paste0("processed_data", sfx); ras_root <- paste0("rasters", sfx)
session <- basename(dirname(script))
script_name <- tools::file_path_sans_ext(basename(script))
out_dir <- file.path(res_root, session, script_name)
unlink(out_dir, recursive = TRUE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
for (d in c(paste0(pd_root, "/Session_", 1:6), ras_root)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Snapshot data folders so we can tell which files this script wrote
snap <- function() {
  f <- list.files(c(pd_root, ras_root), recursive = TRUE, full.names = TRUE)
  setNames(file.mtime(f), f)
}
before <- snap()

# ---- Logging ----
log_con <- file(file.path(out_dir, "console_log.txt"), open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
cat("Script:", script, "\nStarted:", format(Sys.time()), "\n\n")

# ---- Plot naming ----
slug <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (!nzchar(x)) x <- "plot"
  substr(x, 1, 70)
}
.fig <- new.env()
.fig$label <- "plot"
.fig$pages <- character(0)
.fig$widgets <- 0L
new_page <- function(...) .fig$pages <- c(.fig$pages, .fig$label)
setHook("plot.new", function() if (all(par("mfg")[1:2] == 1)) new_page())
setHook("grid.newpage", function() new_page())
tmp_fig <- file.path(tempdir(), "figs")
unlink(tmp_fig, recursive = TRUE); dir.create(tmp_fig)
png(file.path(tmp_fig, "page_%04d.png"), width = 10, height = 7, units = "in", res = 150)

# Interactive Shiny viewers would block an unattended run -> skip them
if (requireNamespace("bayesmove", quietly = TRUE))
  utils::assignInNamespace("shiny_tracks", function(...) {
    message("[runner] shiny_tracks() skipped (interactive app)"); invisible(NULL)
  }, "bayesmove")

# Interactive htmlwidgets (plotly) -> save as html files
if (requireNamespace("htmlwidgets", quietly = TRUE))
  registerS3method("print", "htmlwidget", function(x, ...) {
    .fig$widgets <- .fig$widgets + 1L
    f <- normalizePath(file.path(out_dir, "figures"), mustWork = FALSE)
    f <- file.path(f, sprintf("interactive_%02d_%s.html", .fig$widgets, slug(.fig$label)))
    ok <- tryCatch({ htmlwidgets::saveWidget(x, f, selfcontained = TRUE); TRUE },
                   error = function(e) FALSE)
    if (!ok) htmlwidgets::saveWidget(x, f, selfcontained = FALSE, libdir = "lib")
    unlink(sub("\\.html$", "_files", f), recursive = TRUE)  #empty leftover dir
    message("[runner] saved interactive plot: ", basename(f))
    invisible(x)
  }, envir = asNamespace("htmlwidgets"))

# ---- Run the script expression by expression ----
lines <- readLines(script, warn = FALSE)
# Cap parallel workers/threads so the laptop doesn't overheat (RUNNER_MAX_CORES, default 4)
max_cores <- as.integer(Sys.getenv("RUNNER_MAX_CORES", "4"))
cap <- function(m) {
  n <- as.integer(sub(".*=\\s*", "", m))
  ifelse(n > max_cores, sub("[0-9]+$", max_cores, m), m)
}
pat <- "\\b(workers|ncores|cores|threads|num\\.threads|mc\\.cores)\\s*=\\s*[0-9]+"
for (k in grep(pat, lines)) regmatches(lines[k], gregexpr(pat, lines[k], perl = TRUE)) <-
  lapply(regmatches(lines[k], gregexpr(pat, lines[k], perl = TRUE)), cap)
lines <- gsub("parallel::detectCores\\(\\)|\\bdetectCores\\(\\)", max_cores, lines)
exprs <- parse(text = lines, keep.source = TRUE)
srcrefs <- attr(exprs, "srcref")
n_err <- 0L

comment_label <- function(start_line) {
  # nearest meaningful comment above (or on) the expression's first line
  for (i in seq(start_line, max(1, start_line - 40))) {
    l <- trimws(lines[i])
    if (grepl("^#", l)) {
      txt <- trimws(gsub("^#+|#+$", "", l))
      txt <- sub("^--\\s*|\\s*--$", "", txt)
      if (grepl("[A-Za-z]{3,}", txt) && !grepl("^(library|install|pak::|remotes::)", txt)) return(txt)
    }
  }
  "plot"
}

for (i in seq_along(exprs)) {
  sr <- srcrefs[[i]]
  .fig$label <- comment_label(sr[1])
  code <- lines[sr[1]:sr[3]]
  cat("\n>", paste(code, collapse = "\n+ "), "\n")
  # {BRRR} (GitHub-only) just plays a "finished" sound -> skip
  if (grepl("^\\s*BRRR::", code[1])) next
  # Optional: skip very slow diagnostic-only lines (regex in env var RUNNER_SKIP)
  skip_re <- Sys.getenv("RUNNER_SKIP")
  if (nzchar(skip_re) && any(grepl(skip_re, code))) {
    message("[runner] skipped (slow diagnostic, RUNNER_SKIP)"); next
  }
  # Network errors (timeouts, dropped connections) are retried up to 3 times
  net_re <- "[Tt]imeout|timed out|[Cc]ould not resolve|[Cc]onnection|curl|HTTP error|cannot open URL|download|SSL|Recv failure|vsicurl"
  geom_re <- "Loop [0-9]+ edge|duplicate vertex|crosses edge|Edge [0-9]+ has|is not valid|TopologyException|s2_"
  geom_err <- NULL
  for (attempt in 1:4) {
    retry <- FALSE
    res <- tryCatch(
      withCallingHandlers(withVisible(eval(exprs[[i]], envir = globalenv())),
                          warning = function(w) { message("Warning: ", conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) {
        if (attempt < 4 && grepl(net_re, conditionMessage(e))) {
          message("[runner] network error, retrying (", attempt, "/3) in 30s: ", conditionMessage(e))
          retry <<- TRUE
        } else if (grepl(geom_re, conditionMessage(e))) {
          geom_err <<- conditionMessage(e)
        } else {
          n_err <<- n_err + 1L; message("ERROR (line ", sr[1], "): ", conditionMessage(e))
        }
        NULL
      })
    if (!retry) break
    Sys.sleep(30)
  }
  # Invalid geometries (e.g. live OpenStreetMap data changed since the course was written):
  # retry with planar GEOS instead of spherical s2, then with geometries repaired first
  if (!is.null(geom_err)) {
    message("[runner] geometry error, retrying with sf_use_s2(FALSE): ", geom_err)
    old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
    fixes <- list(
      NULL,
      list(st_union = function(x, y, ...) if (missing(y)) sf::st_union(sf::st_make_valid(x), ...)
                                          else sf::st_union(sf::st_make_valid(x), sf::st_make_valid(y), ...),
           st_intersection = function(x, y, ...) sf::st_intersection(sf::st_make_valid(x), sf::st_make_valid(y), ...)))
    for (fx in fixes) {
      for (nm in names(fx)) assign(nm, fx[[nm]], envir = globalenv())
      res <- tryCatch(withVisible(eval(exprs[[i]], envir = globalenv())),
                      error = function(e) { geom_err <<- conditionMessage(e); NULL })
      if (length(fx)) rm(list = names(fx), envir = globalenv())
      if (!is.null(res)) { message("[runner] geometry retry succeeded"); geom_err <- NULL; break }
      message("[runner] geometry retry failed: ", geom_err)
    }
    suppressMessages(sf::sf_use_s2(old_s2))
    if (!is.null(geom_err)) { n_err <- n_err + 1L; message("ERROR (line ", sr[1], "): ", geom_err) }
  }
  if (!is.null(res) && res$visible)
    tryCatch(print(res$value), error = function(e) message("ERROR printing: ", conditionMessage(e)))
}

graphics.off()

# ---- Name figures ----
pngs <- sort(list.files(tmp_fig, full.names = TRUE))
labs <- .fig$pages
for (k in seq_along(pngs)) {
  lab <- if (k <= length(labs)) labs[k] else "plot"
  file.copy(pngs[k], file.path(out_dir, "figures", sprintf("%03d_%s.png", k, slug(lab))))
}

# ---- Copy data outputs written by this script ----
after <- snap()
new_files <- names(after)[is.na(before[names(after)]) | after > before[names(after)]]
new_files <- new_files[!grepl("modis_crops", new_files)]  #NDVI download cache (large; stays in processed_data*/Session_4)
if (length(new_files)) {
  dd <- file.path(out_dir, "data_outputs"); dir.create(dd, showWarnings = FALSE)
  big <- character(0)
  for (f in new_files) {
    if (file.size(f) > 300 * 1024^2) big <- c(big, f) else file.copy(f, file.path(dd, basename(f)), overwrite = TRUE)
  }
  if (length(big)) writeLines(c("Large files left in place (not copied, too big):", normalizePath(big)),
                              file.path(dd, "LARGE_FILES_LOCATION.txt"))
}

cat("\n\nFinished:", format(Sys.time()), "\nErrors:", n_err, "\nFigures:", length(pngs),
    "\nInteractive plots:", .fig$widgets, "\nData outputs:", length(new_files), "\n")
sink(type = "message"); sink()
close(log_con)
writeLines(c(script, n_err, length(pngs), .fig$widgets, length(new_files)), file.path(out_dir, ".status"))
})
