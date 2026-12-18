#!/usr/bin/env Rscript
# Headless runner for the MODIS 250 m NDVI download (R/download_modis_ndvi.R), e.g. on nimbus in tmux:
#   Rscript R/run_modis_download.R list               # composites on the server, no download (< 1 min)
#   Rscript R/run_modis_download.R test               # 2024 (46 composites, incl. 3 from NASA LP DAAC), then 4 km
#   Rscript R/run_modis_download.R download           # every composite, 2000 on (~1,170, ~6 GB)
#   Rscript R/run_modis_download.R download 2020 2022 # a year range
#   Rscript R/run_modis_download.R update             # also re-read composites NASA reprocessed
#   Rscript R/run_modis_download.R 4km                # PRISM 4 km stacks of what is on disk
#   Rscript R/run_modis_download.R greenness          # relative greenness + NDVI anomalies (4 km)
#   Rscript R/run_modis_download.R all                # download, 4km, greenness
# Unattended:
#   tmux new -s modis 'Rscript R/run_modis_download.R all 2>&1 | tee -a modis_run.log'
# Resumes automatically: finished files are skipped. Progress is also appended to
# <datasets: modis_ndvi>/download_log.txt. ntfy alerts: start, finish and errors only.
# Composites missing from the Planetary Computer come from NASA LP DAAC and need an Earthdata
# login in ~/.netrc (see config.yml modis:); without it they are skipped and logged.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_modis_ndvi.R"))

what <- if (length(args) >= 1) args[1] else "all"
y0 <- if (length(args) >= 2) as.integer(args[2]) else NULL
y1 <- if (length(args) >= 3) as.integer(args[3]) else y0
years <- if (!is.null(y0)) y0:y1 else NULL
steps <- switch(what,
                list = "list", test = c("test", "4km_test"), download = "download", update = "update",
                `4km` = "4km", greenness = "greenness", all = c("download", "4km", "greenness"),
                stop("Unknown step '", what, "'. Use list, test, download, update, 4km, greenness or all."))

if (what == "list") {
  inv <- modis_inventory(years = years)
  print(stats::aggregate(doy ~ sensor + source, inv, length))
  print(stats::aggregate(cbind(composites = doy) ~ year + sensor, inv, length), row.names = FALSE)
  quit(save = "no")
}

host <- Sys.info()[["nodename"]]
modis_log("Start on ", host, ": ", what, if (!is.null(years)) paste0(" ", y0, "-", y1) else "")
notify(sprintf("Started on %s: %s", host, what), title = "MODIS NDVI download started",
       tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch({
  for (s in steps) switch(s,
    test = get_modis(years = 2024),
    `4km_test` = build_modis_4km(years = 2024),
    download = get_modis(years = years),
    update = get_modis(years = years, update = TRUE),
    `4km` = build_modis_4km(years = years),
    greenness = build_modis_greenness())
}, error = function(e) {
  modis_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s (%s): %s", host, what, conditionMessage(e)),
         title = "MODIS NDVI download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
fs <- list.files(data_path("modis_ndvi"), "^modis_ndvi_.*\\.tif$", recursive = TRUE, full.names = TRUE)
gb <- sum(file.size(fs)) / 2^30
modis_log("Done (", what, ") in ", hrs, " h; ", length(fs), " composites, ", round(gb, 1), " GB on disk")
notify(sprintf("Done on %s in %s h: %s; %d composites, %.1f GB on disk", host, hrs, what, length(fs), gb),
       title = "MODIS NDVI download complete", tags = "tada", important = TRUE)
