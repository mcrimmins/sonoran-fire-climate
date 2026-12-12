#!/usr/bin/env Rscript
# Headless runner for the PRISM download, e.g. on a home server:
#   Rscript R/run_prism_download.R                 # all elements in config.yml, 1981-current year
#   Rscript R/run_prism_download.R ppt 1981 2025   # one element, year range
# Resumes automatically: finished element-years are skipped.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_prism_daily.R"))

cfg <- load_config()
elements <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else cfg$prism$elements
y0 <- if (length(args) >= 2) as.integer(args[2]) else 1981L
y1 <- if (length(args) >= 3) as.integer(args[3]) else as.integer(format(Sys.Date(), "%Y"))

host <- Sys.info()[["nodename"]]
message("Elements: ", paste(elements, collapse = ", "), "; years ", y0, "-", y1)
notify(sprintf("Started on %s: %s, %d-%d", host, paste(elements, collapse = ","), y0, y1),
       title = "PRISM download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
result <- tryCatch({
  for (el in elements) {
    get_prism_range(elements = el, years = y0:y1)
    notify(sprintf("Finished %s %d-%d on %s", el, y0, y1, host),
           title = "PRISM download: element done", tags = "white_check_mark")
  }
  "ok"
}, error = function(e) {
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "PRISM download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
notify(sprintf("All done on %s in %s h: %s, %d-%d", host, hrs, paste(elements, collapse = ","), y0, y1),
       title = "PRISM download complete", tags = "tada", important = TRUE)
message("Done: ", Sys.time())
