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

message("Elements: ", paste(elements, collapse = ", "), "; years ", y0, "-", y1)
get_prism_range(elements = elements, years = y0:y1)
message("Done: ", Sys.time())
