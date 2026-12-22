#!/usr/bin/env Rscript
# Headless runner for the weekly green, senesced and exotic annual grass cover maps (R/download_rcmap_eag.R):
#   Rscript R/run_rcmap_eag_download.R list                # weeks on the server, no download
#   Rscript R/run_rcmap_eag_download.R test                # 3 weeks of 2024, check against the server's total, 4 km
#   Rscript R/run_rcmap_eag_download.R download            # every week on the server (~960 files, ~45 GB; more than a day)
#   Rscript R/run_rcmap_eag_download.R download 2020 2022  # a year range
#   Rscript R/run_rcmap_eag_download.R 4km                 # PRISM 4 km copy of what is on disk
#   Rscript R/run_rcmap_eag_download.R all                 # download, then 4km
# Unattended:
#   tmux new -s rcmap 'Rscript R/run_rcmap_eag_download.R all 2>&1 | tee -a rcmap_run.log'
# Finished files are skipped, so run it again after a stop or when new weeks come out.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_rcmap_eag.R"))

what <- if (length(args) >= 1) args[1] else "all"
y0 <- if (length(args) >= 2) as.integer(args[2]) else NULL
years <- if (!is.null(y0)) y0:(if (length(args) >= 3) as.integer(args[3]) else y0) else NULL
steps <- switch(what, list = "list", test = c("test", "4km_test"), download = "download", `4km` = "4km",
                all = c("download", "4km"), stop("Unknown step '", what, "'. Use list, test, download, 4km or all."))

if (what == "list") {
  for (k in rcmap_components()) {
    w <- rcmap_weeks(k)
    cat(sprintf("%s: %d weeks, %s to %s\n", k, nrow(w), min(w$image_start), max(w$image_end)))
  }
  quit(save = "no")
}

host <- Sys.info()[["nodename"]]
rcmap_log("Start on ", host, ": ", what, if (!is.null(years)) paste0(" ", min(years), "-", max(years)) else "")
notify(sprintf("Started on %s: %s", host, what), title = "RCMAP weekly grass download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch({
  for (s in steps) switch(s,
    test = { get_rcmap_eag(2024, weeks = c(10, 24, 38)); check_rcmap_total(2024, 24) },
    `4km_test` = build_rcmap_4km(2024),
    download = get_rcmap_eag(years),
    `4km` = build_rcmap_4km(years))
}, error = function(e) {
  rcmap_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s (%s): %s", host, what, conditionMessage(e)),
         title = "RCMAP weekly grass download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
fs <- list.files(data_path("rcmap_eag"), "^rcmap_.*\\.tif$", recursive = TRUE, full.names = TRUE)
rcmap_log("Done (", what, ") in ", hrs, " h; ", length(fs), " files, ", round(sum(file.size(fs)) / 1e9, 1), " GB on disk")
notify(sprintf("Done on %s in %s h: %s; %d files on disk", host, hrs, what, length(fs)),
       title = "RCMAP weekly grass download complete", tags = "tada", important = TRUE)
