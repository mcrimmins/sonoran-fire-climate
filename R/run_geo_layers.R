#!/usr/bin/env Rscript
# Headless runner for the land layers (land cover, fuels, WUI, roads, power lines, railroads, terrain, ownership):
#   Rscript R/run_geo_layers.R test                 # the small layers, one NLCD year and the 4 km table
#   Rscript R/run_geo_layers.R                      # everything, then the 4 km table and the table of fires
#   Rscript R/run_geo_layers.R nlcd landfire        # named layers only
#   Rscript R/run_geo_layers.R build                # only rebuild the tables from what is on disk
# Unattended:
#   tmux new -s geo 'Rscript R/run_geo_layers.R 2>&1 | tee -a geo_run.log'
# Finished files are skipped, so run it again to resume. One layer failing doesn't stop the others.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/build_geo_4km.R"))
for (p in c("jsonlite")) if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")

cfg <- load_config()
steps <- list(terrain = get_terrain, roads = get_roads, power_lines = get_power_lines, railroads = get_railroads,
              ownership = get_ownership, landfire = get_landfire, wui = get_wui, nlcd = get_nlcd)
if (length(args) == 0) args <- c(names(steps), "build")
if (identical(args, "test")) {
  steps$nlcd <- function() get_nlcd(cfg$nlcd$end_year)
  args <- c("terrain", "roads", "power_lines", "railroads", "ownership", "nlcd", "build")
}
bad <- setdiff(args, c(names(steps), "build"))
if (length(bad)) stop("Unknown step: ", paste(bad, collapse = ", "), ". Use test, build or: ", paste(names(steps), collapse = ", "))
steps$build <- function() { build_geo_4km(); build_fire_geo() }

host <- Sys.info()[["nodename"]]
notify(sprintf("Started on %s: %s", host, paste(args, collapse = ", ")), title = "Land layers started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
failed <- character(0)
for (s in args) tryCatch(steps[[s]](), error = function(e) {
  geo_log("geo_4km", "FAILED ", s, ": ", conditionMessage(e))
  failed <<- c(failed, s)
})
mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")))
if (length(failed)) {
  notify(sprintf("On %s, failed: %s. Run again to retry.", host, paste(failed, collapse = ", ")),
         title = "Land layers ERROR", priority = "high", tags = "rotating_light")
  stop("Failed: ", paste(failed, collapse = ", "), call. = FALSE)
}
notify(sprintf("Done on %s in %d min", host, mins), title = "Land layers complete", tags = "tada", important = TRUE)
