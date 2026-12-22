#!/usr/bin/env Rscript
# Headless runner for the PRISM monthly download (R/download_prism_monthly.R), e.g. on a home server:
#   Rscript R/run_prism_monthly_download.R ppt 1895 1895   # test: one element, one year (12 files)
#   Rscript R/run_prism_monthly_download.R                 # all elements in config.yml, 1895 to now
# Resumes automatically. Run it again any time to add new months and replace revised ones.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/download_prism_monthly.R"))

cfg <- load_config()
elements <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else cfg$prism$elements
bad <- setdiff(elements, cfg$prism$elements)
if (length(bad) > 0) stop("Unknown element: ", paste(bad, collapse = ", "), ". Use: ", paste(cfg$prism$elements, collapse = ", "))
y0 <- if (length(args) >= 2) as.integer(args[2]) else as.integer(substr(cfg$prism_monthly$start_month, 1, 4))
y1 <- if (length(args) >= 3) as.integer(args[3]) else as.integer(format(Sys.Date(), "%Y"))

host <- Sys.info()[["nodename"]]
what <- sprintf("%s, %d-%d", paste(elements, collapse = ","), y0, y1)
message("PRISM monthly: ", what)
notify(sprintf("Started on %s: %s", host, what), title = "PRISM monthly download started",
       tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
gaps <- tryCatch({
  g <- list()
  for (el in elements) {
    g[[el]] <- get_prism_monthly_range(elements = el, years = y0:y1)
    notify(sprintf("Finished %s %d-%d on %s", el, y0, y1, host),
           title = "PRISM monthly: element done", tags = "white_check_mark")
  }
  do.call(rbind, g)
}, error = function(e) {
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "PRISM monthly download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
if (nrow(gaps) > 0) {
  message("Months still missing (run the same command again to retry):\n  ",
          paste(gaps$element, gaps$month, collapse = "\n  "))
}
notify(sprintf("Done on %s in %s h: %s. Missing months: %d", host, hrs, what, nrow(gaps)),
       title = "PRISM monthly download complete", tags = if (nrow(gaps)) "warning" else "tada", important = TRUE)
message("Done: ", Sys.time())
