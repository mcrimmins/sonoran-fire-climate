#!/usr/bin/env Rscript
# Headless runner for the hourly URMA/RTMA download (2.5 km, public AWS buckets, no key):
#   Rscript R/run_urma_download.R 2024-06-15                    # quick test: one local day
#   Rscript R/run_urma_download.R 2024-06-01 2024-06-30         # every day in a range
#   Rscript R/run_urma_download.R fire_dates.csv                # dates in a CSV `date` column,
#                                                               # plus days_before/days_after (config.yml)
# Unattended:
#   tmux new -s urma 'Rscript R/run_urma_download.R fire_dates.csv 2>&1 | tee -a urma_run.log'
# Resumes automatically: finished days are skipped. Progress is appended to
# <raw_dir>/urma/download_log.txt. About 0.5-1 min and ~30 MB saved per day (~1.2 GB fetched).

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
for (p in c("terra", "curl")) if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
setwd(here::here())
source(here::here("R/download_urma_hourly.R"))

if (length(args) == 0) stop("Give a date, a date range, or a CSV of fire dates (see the header)")
cfg <- load_config()
if (grepl("\\.csv$", args[1])) {
  dates <- fire_window_dates(args[1])
  what <- sprintf("%s (+%d/-%d days)", basename(args[1]), cfg$urma$days_after, cfg$urma$days_before)
} else {
  d0 <- as.Date(args[1]); d1 <- if (length(args) >= 2) as.Date(args[2]) else d0
  dates <- seq(d0, d1, by = "day")
  what <- if (d0 == d1) format(d0) else paste(d0, "to", d1)
}
dates <- dates[dates >= as.Date(cfg$urma$start_date) & dates < Sys.Date()]
if (length(dates) == 0) stop("No dates on or after ", cfg$urma$start_date)

host <- Sys.info()[["nodename"]]
urma_log("Start on ", host, ": ", length(dates), " local days from ", what)
notify(sprintf("Started on %s: %d days from %s", host, length(dates), what),
       title = "URMA download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch(get_urma_dates(dates), error = function(e) {
  urma_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "URMA download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
urma_log("All done in ", hrs, " h")
notify(sprintf("All done on %s in %s h: %d days", host, hrs, length(dates)),
       title = "URMA download complete", tags = "tada", important = TRUE)
