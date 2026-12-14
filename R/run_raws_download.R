#!/usr/bin/env Rscript
# Headless runner for the RAWS hourly download (FEMS API), e.g. on a server in tmux:
#   Rscript R/run_raws_download.R stations             # list stations in the box, then stop
#   Rscript R/run_raws_download.R 21202 2024 2024      # quick test: one station, one year
#   Rscript R/run_raws_download.R 21202                # one station, full period of record
#   Rscript R/run_raws_download.R                      # all stations, full period of record
#   Rscript R/run_raws_download.R all 2000 2026        # all stations, a year range
# NFDRS outputs instead of weather: put "nfdrs" first, then the same arguments, e.g.
#   Rscript R/run_raws_download.R nfdrs 21202 2024 2024
#   Rscript R/run_raws_download.R nfdrs                # all stations, full period of record
# Unattended:
#   tmux new -s raws 'Rscript R/run_raws_download.R 2>&1 | tee -a raws_run.log'
#   tmux new -s nfdrs 'Rscript R/run_raws_download.R nfdrs 2>&1 | tee -a nfdrs_run.log'
# Needs FEMS_USER and FEMS_KEY in ~/.Renviron (see README). Resumes automatically: finished
# station-years are skipped. Progress is appended to <raw_dir>/raws/download_log.txt.
# One request at a time, so it is safe to run alongside the PRISM/gridMET downloads.

args <- commandArgs(trailingOnly = TRUE)
mode <- "weather"
if (length(args) >= 1 && args[1] == "nfdrs") { mode <- "NFDRS"; args <- args[-1] }
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
for (p in c("httr", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
setwd(here::here())
source(here::here(if (mode == "NFDRS") "R/download_raws_nfdrs.R" else "R/download_raws_hourly.R"))

invisible(fems_credentials())   # fail now, not hours in, if the key is missing (never print it)
host <- Sys.info()[["nodename"]]

if (length(args) >= 1 && args[1] == "stations") {
  st <- get_raws_stations(refresh = TRUE)
  cols <- intersect(c("station_id", "station_name", "state", "latitude", "longitude", "elevation",
                      "station_status", "period_record_start", "period_record_stop", "in_study_area"),
                    names(st))
  print(st[, cols], row.names = FALSE)
  cat("\n", nrow(st), " stations saved to ", data_path("raws", "stations.csv"), "\n", sep = "")
  quit(save = "no")
}

ids <- if (length(args) >= 1 && args[1] != "all") strsplit(args[1], ",")[[1]] else NULL
years <- if (length(args) >= 3) as.integer(args[2]):as.integer(args[3]) else
  if (length(args) == 2) as.integer(args[2]):as.integer(format(Sys.Date(), "%Y")) else NULL
what <- sprintf("%s; stations %s; years %s", mode,
                if (is.null(ids)) "all in box" else paste(ids, collapse = ","),
                if (is.null(years)) "period of record" else paste(range(years), collapse = "-"))

raws_log("Start on ", host, ": ", what)
notify(sprintf("Started on %s: %s", host, what), title = "RAWS download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
run <- if (mode == "NFDRS") get_raws_nfdrs_range else get_raws_range
failed <- tryCatch(run(station_ids = ids, years = years), error = function(e) {
  raws_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "RAWS download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
msg <- sprintf("Done on %s in %s h: %s; %d station-year(s) failed%s", host, hrs, what,
               length(failed), if (length(failed)) " (rerun to retry)" else "")
raws_log(msg)
notify(msg, title = "RAWS download complete", important = TRUE,
       tags = if (length(failed)) "warning" else "tada",
       priority = if (length(failed)) "high" else "default")
