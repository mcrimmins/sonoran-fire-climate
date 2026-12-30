#!/usr/bin/env Rscript
# Summaries of the ERA5 files for catalog/era5.qmd (R/build_era5_summary.R; settings: config.yml era5_summary), on nimbus:
#   Rscript R/run_era5_summary.R test       # one summer month: checks the files, prints values, times the full run; keeps nothing
#   Rscript R/run_era5_summary.R            # everything new or changed since the last run
#   Rscript R/run_era5_summary.R land       # one set: land, regional or synoptic
#   Rscript R/run_era5_summary.R fresh      # redo everything
# Long run: tmux new -s era5sum 'Rscript R/run_era5_summary.R 2>&1 | tee -a era5_summary_run.log'
# It can be stopped at any time; a rerun continues where it was. Then publish: tools/publish_site.sh

args <- commandArgs(trailingOnly = TRUE)
setwd(here::here())
source(here::here("R/build_era5_summary.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh", names(era5_sets))) stop("Unknown step '", what, "'. Use nothing, test, fresh, land, regional or synoptic.")

test_era5 <- function() {
  files <- era5_file_table(); s <- load_config()$era5_summary
  month <- as.Date("2020-07-01"); out <- data_path("era5_summary", "test"); unlink(out, recursive = TRUE); on.exit(unlink(out, recursive = TRUE))
  total <- 0
  for (set in names(era5_sets)) {
    t0 <- Sys.time(); r <- build_era5_set(set, files, months = month, out_dir = out)
    if (is.null(r)) next
    sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    n <- length(unique(files$month[files$product == era5_sets[[set]][1]])); total <- total + sec * n
    d <- r$daily[r$daily$region == "Study area", ]; v <- names(r$fun)
    cat("\n", set, ", July 2020, study area (", r$region_cells[[1]], " cells), daily values:\n", sep = "")
    print(data.frame(variable = v, unit = unname(r$units), lowest = vapply(d[v], min, 0, na.rm = TRUE), mean = vapply(d[v], mean, 0, na.rm = TRUE),
                     highest = vapply(d[v], max, 0, na.rm = TRUE)), digits = 3, row.names = FALSE)
    k <- r$checks; bad <- k[k$found < k$expected | k$outside > 0 | k$duplicates > 0 | (k$all_missing > 0 & k$variable != "cin"), ]   # cin: empty where there is none
    if (nrow(bad)) { cat("Look at these:\n"); print(bad, digits = 4, row.names = FALSE) } else cat("Every hour is there and every value is plausible.\n")
    cat(sprintf("%.0f seconds for one month\n", sec))
  }
  same <- vapply(names(era5_sets), function(set) compare_gdal(files, set, month), NA)
  cat(if (all(same)) "\nOur reader agrees with GDAL: OK\n" else "\nOur reader and GDAL DIFFER, or could not be compared: stop here and send Claude everything above\n")
  cat(sprintf("Full run: up to about %.1f hours with %d months at a time (less if the disk keeps up)\n", total / s$workers / 3600 * 1.3, s$workers))
}

if (what == "test") {
  test_era5()
} else {
  t0 <- Sys.time()
  tryCatch(build_era5_summary(if (what %in% names(era5_sets)) what else names(era5_sets), overwrite = what == "fresh"),
           error = function(e) { notify(conditionMessage(e), title = "ERA5 summaries stopped", priority = "high"); stop(e) })
  era5_say(sprintf("Done in %.0f min. Results are in %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), data_path("era5_summary")))
  notify("Now publish the site to update the ERA5 page", title = "ERA5 summaries done", important = TRUE)
}
