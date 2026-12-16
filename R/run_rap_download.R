#!/usr/bin/env Rscript
# Headless runner for the RAP download (R/download_rap.R), e.g. on nimbus in tmux:
#   Rscript R/run_rap_download.R test               # cover + production for 2024 only (~0.7 GB)
#   Rscript R/run_rap_download.R annual             # cover + production, 1986-last year (~26 GB)
#   Rscript R/run_rap_download.R annual 2000 2010   # a year range
#   Rscript R/run_rap_download.R 16day              # 16-day production polygon means (API, ~30 min) + 0.25 deg map stacks
#   Rscript R/run_rap_download.R 4km                # PRISM 4 km convenience copy of what is on disk
#   Rscript R/run_rap_download.R update             # re-read years RAP revised on the server
#   Rscript R/run_rap_download.R all                # annual, then 16day, then 4km
# Unattended:
#   tmux new -s rap 'Rscript R/run_rap_download.R all 2>&1 | tee -a rap_run.log'
# Resumes automatically: finished years and polygons are skipped. Progress is also appended to
# <datasets: rap>/download_log.txt. ntfy alerts: start, finish and errors only.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_rap.R"))

what <- if (length(args) >= 1) args[1] else "all"
y0 <- if (length(args) >= 2) as.integer(args[2]) else NULL
y1 <- if (length(args) >= 3) as.integer(args[3]) else y0
years <- if (!is.null(y0)) y0:y1 else NULL
steps <- switch(what,
                test = "test", annual = "annual", `16day` = "16day", `4km` = "4km",
                update = "update", all = c("annual", "16day", "4km"),
                stop("Unknown step '", what, "'. Use test, annual, 16day, 4km, update or all."))

host <- Sys.info()[["nodename"]]
rap_log("Start on ", host, ": ", what, if (!is.null(years)) paste0(" ", y0, "-", y1) else "")
notify(sprintf("Started on %s: %s", host, what), title = "RAP download started",
       tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch({
  for (s in steps) switch(s,
    test = get_rap_annual(years = 2024),
    annual = get_rap_annual(years = years),
    update = get_rap_annual(years = years, update = TRUE),
    `16day` = { get_rap_16day(); build_rap_16day_grid() },
    `4km` = build_rap_4km())
}, error = function(e) {
  rap_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s (%s): %s", host, what, conditionMessage(e)),
         title = "RAP download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
gb <- sum(file.size(list.files(data_path("rap"), "\\.tif$", recursive = TRUE, full.names = TRUE))) / 2^30
rap_log("Done (", what, ") in ", hrs, " h; ", round(gb, 1), " GB of RAP rasters on disk")
notify(sprintf("Done on %s in %s h: %s; %.1f GB on disk", host, hrs, what, gb),
       title = "RAP download complete", tags = "tada", important = TRUE)
