#!/usr/bin/env Rscript
# Headless runner for the RPMS download (R/download_rpms.R), e.g. on nimbus in tmux:
#   Rscript R/run_rpms_download.R list               # what is on the server, no download (< 1 min)
#   Rscript R/run_rpms_download.R test               # NDVI + PPA, 2024 annual only (2 files)
#   Rscript R/run_rpms_download.R download           # every file on the server (2016 on)
#   Rscript R/run_rpms_download.R download 2020 2022 # a year range
#   Rscript R/run_rpms_download.R update             # also re-read files revised on the server
#   Rscript R/run_rpms_download.R 4km                # PRISM 4 km copy of what is on disk
#   Rscript R/run_rpms_download.R all                # download, then 4km
# Unattended:
#   tmux new -s rpms 'Rscript R/run_rpms_download.R all 2>&1 | tee -a rpms_run.log'
# Resumes automatically: finished files are skipped. Progress is also appended to
# <datasets: rpms>/download_log.txt. ntfy alerts: start, finish and errors only.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_rpms.R"))

what <- if (length(args) >= 1) args[1] else "all"
y0 <- if (length(args) >= 2) as.integer(args[2]) else NULL
y1 <- if (length(args) >= 3) as.integer(args[3]) else y0
years <- if (!is.null(y0)) y0:y1 else NULL
steps <- switch(what,
                list = "list", test = "test", download = "download", update = "update",
                `4km` = "4km", all = c("download", "4km"),
                stop("Unknown step '", what, "'. Use list, test, download, update, 4km or all."))

if (what == "list") {
  inv <- rpms_inventory(years = years)
  print(stats::aggregate(remote_size ~ product + period, inv, function(x) sprintf("%d files, %.0f GB", length(x), sum(x) / 1e9)))
  quit(save = "no")
}

host <- Sys.info()[["nodename"]]
rpms_log("Start on ", host, ": ", what, if (!is.null(years)) paste0(" ", y0, "-", y1) else "")
notify(sprintf("Started on %s: %s", host, what), title = "RPMS download started",
       tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch({
  for (s in steps) switch(s,
    test = get_rpms(years = 2024, periods = "annual"),
    download = get_rpms(years = years),
    update = get_rpms(years = years, update = TRUE),
    `4km` = build_rpms_4km())
}, error = function(e) {
  rpms_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s (%s): %s", host, what, conditionMessage(e)),
         title = "RPMS download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
fs <- list.files(data_path("rpms"), "^rpms_.*\\.tif$", recursive = TRUE, full.names = TRUE)
gb <- sum(file.size(fs)) / 2^30
rpms_log("Done (", what, ") in ", hrs, " h; ", length(fs), " files, ", round(gb, 1), " GB on disk")
notify(sprintf("Done on %s in %s h: %s; %d files, %.1f GB on disk", host, hrs, what, length(fs), gb),
       title = "RPMS download complete", tags = "tada", important = TRUE)
