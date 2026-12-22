#!/usr/bin/env Rscript
# Headless runner for the FIRMS active fire detections, e.g. on a home server in tmux:
#   Rscript R/run_firms_download.R 2024 2024 VIIRS_SNPP   # quick test, one sensor-year
#   Rscript R/run_firms_download.R                        # all sensors in config.yml, full record
#   Rscript R/run_firms_download.R 2012 2026 VIIRS_SNPP,VIIRS_NOAA20
# Unattended:
#   tmux new -s firms 'Rscript R/run_firms_download.R 2>&1 | tee -a firms_run.log'
# Needs FIRMS_MAP_KEY in ~/.Renviron (see README). Run again any time to resume, to add recent days,
# or to replace near-real-time data with the science-quality version.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_firms.R"))

cfg <- load_config()
y0 <- if (length(args) >= 1) as.integer(args[1]) else 2000L
y1 <- if (length(args) >= 2) as.integer(args[2]) else as.integer(format(Sys.Date(), "%Y"))
sensors <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else unlist(cfg$firms$sensors)
if (anyNA(c(y0, y1)) || y0 > y1) stop("Usage: Rscript R/run_firms_download.R [first_year] [last_year] [sensor,sensor]")

host <- Sys.info()[["nodename"]]
what <- sprintf("%d-%d, %s", y0, y1, paste(sensors, collapse = ", "))
firms_log("Start on ", host, ": ", what)
notify(sprintf("Started on %s: %s", host, what),
       title = "FIRMS download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch(get_firms(y0:y1, sensors), error = function(e) {
  msg <- firms_mask(conditionMessage(e))
  firms_log("STOPPED: ", msg)
  notify(sprintf("Stopped on %s: %s", host, msg),
         title = "FIRMS download ERROR", priority = "high", tags = "rotating_light")
  stop(msg, call. = FALSE)
})
mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
firms_log("All done in ", mins, " min")
notify(sprintf("All done on %s in %s min: %s", host, mins, what),
       title = "FIRMS download complete", tags = "tada", important = TRUE)
