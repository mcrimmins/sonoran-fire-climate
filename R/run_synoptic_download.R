#!/usr/bin/env Rscript
# Headless runner for the Synoptic station download, e.g. on a home server in tmux:
#   Rscript R/run_synoptic_download.R stations         # list the stations it would fetch, then stop
#   Rscript R/run_synoptic_download.R trial            # ~20 station-years, then projected time and size
#   Rscript R/run_synoptic_download.R                  # all kept stations, full record
#   Rscript R/run_synoptic_download.R KPHX,AZM01 2020 2024
# Unattended:
#   tmux new -s synoptic 'Rscript R/run_synoptic_download.R 2>&1 | tee -a synoptic_run.log'
# Needs SYNOPTIC_TOKEN in ~/.Renviron (see README). Run again any time to resume. Run only one at a time:
# accounts allow one request at once by default.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_synoptic.R"))
invisible(synoptic_token())   # fail now if the token is missing

mode <- if (length(args) >= 1) args[1] else "all"
if (mode == "stations") {
  st <- get_synoptic_stations(refresh = TRUE, all = TRUE)
  print(st[st$keep, c("stid", "name", "network", "elevation_ft", "km_to_study_area", "record_start", "record_end")], row.names = FALSE)
  cat("\nStations by network (FALSE = left out: too far or too high)\n"); print(table(st$network, keep = st$keep))
  quit(save = "no")
}
if (mode == "trial") { synoptic_trial(); quit(save = "no") }

stations <- if (mode != "all") strsplit(mode, ",")[[1]] else NULL
this <- as.integer(format(Sys.time(), "%Y", tz = "UTC"))
years <- if (length(args) >= 2) as.integer(args[2]):(if (length(args) >= 3) as.integer(args[3]) else this) else NULL
host <- Sys.info()[["nodename"]]
what <- paste0("stations ", if (is.null(stations)) "all kept" else mode, ", years ",
               if (is.null(years)) "full record" else paste(range(years), collapse = "-"))
synoptic_log("Start on ", host, ": ", what)
notify(sprintf("Started on %s: %s", host, what), title = "Synoptic download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
failed <- tryCatch(get_synoptic_range(stations, years), error = function(e) {
  msg <- synoptic_mask(conditionMessage(e))
  synoptic_log("STOPPED: ", msg)
  notify(sprintf("Stopped on %s: %s", host, msg), title = "Synoptic download ERROR", priority = "high", tags = "rotating_light")
  stop(msg, call. = FALSE)
})
msg <- sprintf("Done on %s in %.1f h: %s; %d station-year(s) failed%s", host,
               as.numeric(difftime(Sys.time(), t0, units = "hours")), what, length(failed),
               if (length(failed)) " (run again to retry)" else "")
synoptic_log(msg)
notify(msg, title = "Synoptic download complete", important = TRUE, tags = if (length(failed)) "warning" else "tada")
