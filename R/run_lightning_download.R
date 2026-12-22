#!/usr/bin/env Rscript
# Headless runner for the NCEI lightning tiles, e.g. on a home server in tmux:
#   Rscript R/run_lightning_download.R             # 1987 to now
#   Rscript R/run_lightning_download.R 2024 2024   # quick test, one year
# Unattended:
#   tmux new -s lightning 'Rscript R/run_lightning_download.R 2>&1 | tee -a lightning_run.log'
# Run again any time to resume or to add recent days. Safe alongside the ERA5 downloads
# (different server, one request at a time).

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_lightning.R"))

cfg <- load_config()
y0 <- if (length(args) >= 1) as.integer(args[1]) else as.integer(cfg$lightning$start_year)
y1 <- if (length(args) >= 2) as.integer(args[2]) else as.integer(format(Sys.Date(), "%Y"))
if (anyNA(c(y0, y1)) || y0 > y1) stop("Usage: Rscript R/run_lightning_download.R [first_year] [last_year]")

host <- Sys.info()[["nodename"]]
lightning_log("Start on ", host, ": years ", y0, "-", y1)
notify(sprintf("Started on %s: %d-%d", host, y0, y1),
       title = "Lightning download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch(get_lightning(y0:y1), error = function(e) {
  lightning_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "Lightning download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
lightning_log("All done in ", mins, " min")
notify(sprintf("All done on %s in %s min: %d-%d", host, mins, y0, y1),
       title = "Lightning download complete", tags = "tada", important = TRUE)
