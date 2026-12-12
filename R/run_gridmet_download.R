#!/usr/bin/env Rscript
# Headless runner for the gridMET download, e.g. on a home server in screen/tmux:
#   Rscript R/run_gridmet_download.R                    # all vars in config.yml, 1979-current year
#   Rscript R/run_gridmet_download.R erc,bi 1979 2025   # some vars, year range
#   Rscript R/run_gridmet_download.R erc 2024 2024      # quick test, one file
# Unattended:
#   tmux new -s gridmet 'Rscript R/run_gridmet_download.R 2>&1 | tee -a gridmet_run.log'
# Resumes automatically: finished variable-years are skipped. Progress is also appended to
# <raw_dir>/gridmet/download_log.txt. Safe to run alongside the PRISM download (different
# server, one request at a time).

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_gridmet_daily.R"))

cfg <- load_config()
vars <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else cfg$gridmet$vars
y0 <- if (length(args) >= 2) as.integer(args[2]) else 1979L
y1 <- if (length(args) >= 3) as.integer(args[3]) else as.integer(format(Sys.Date(), "%Y"))
bad <- setdiff(vars, names(gridmet_vars))
if (length(bad) > 0) stop("Unknown gridMET variable(s): ", paste(bad, collapse = ", "))

options(timeout = max(3600, getOption("timeout")))   # full CONUS files can be large
host <- Sys.info()[["nodename"]]
gridmet_log("Start on ", host, ": ", paste(vars, collapse = ","), "; years ", y0, "-", y1)
notify(sprintf("Started on %s: %s, %d-%d", host, paste(vars, collapse = ","), y0, y1),
       title = "gridMET download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
result <- tryCatch({
  for (v in vars) {
    get_gridmet_range(vars = v, years = y0:y1)
    gridmet_log("Finished ", v, " ", y0, "-", y1)
    notify(sprintf("Finished %s %d-%d on %s", v, y0, y1, host),
           title = "gridMET download: variable done", tags = "white_check_mark")
  }
  "ok"
}, error = function(e) {
  gridmet_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "gridMET download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
gridmet_log("All done in ", hrs, " h")
notify(sprintf("All done on %s in %s h: %s, %d-%d", host, hrs, paste(vars, collapse = ","), y0, y1),
       title = "gridMET download complete", tags = "tada", important = TRUE)
