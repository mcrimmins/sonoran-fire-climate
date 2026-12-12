#!/usr/bin/env Rscript
# Headless runner for the ERA5 / ERA5-Land download (Copernicus CDS; needs ecmwfr_PAT in
# ~/.Renviron, see R/download_era5.R). Products are defined in config.yml (era5: products).
#   Rscript R/run_era5_download.R land 2024 2024 6         # quick test: one month (June 2024)
#   Rscript R/run_era5_download.R land 2024 2024           # one product, one year
#   Rscript R/run_era5_download.R land                     # one product, start_year to latest
#   Rscript R/run_era5_download.R synoptic_pl,synoptic_sl  # several products, one after another
#   Rscript R/run_era5_download.R core                     # products in config era5: core (map typing)
#   Rscript R/run_era5_download.R all                      # products in config era5: all, in priority order
# Each CDS request waits in the CDS queue, so run each product in its own tmux session; the
# CDS serves a few requests per user at once:
#   tmux new -s era5land 'Rscript R/run_era5_download.R land 2>&1 | tee -a era5_land_run.log'
#   tmux new -s era5pl   'Rscript R/run_era5_download.R synoptic_pl 2>&1 | tee -a era5_pl_run.log'
#   tmux new -s era5sl   'Rscript R/run_era5_download.R synoptic_sl,regional_sl 2>&1 | tee -a era5_sl_run.log'
# Free space: "core" (map typing) is ~80 GB; "all" adds ~160 GB more. Set era5: out_dir in config_local.yml to use
# another disk. The script stops a product when less than era5: min_free_gb is left.
# Resumes automatically: finished months are skipped. Progress is appended to
# <raw_dir>/era5/download_log.txt.

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
for (p in c("ecmwfr", "ncdf4")) if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
setwd(here::here())
source(here::here("R/download_era5.R"))

era5_check_key()   # fail now, not hours in, if the token is missing (never print it)
cfg <- load_config()
if (length(args) == 0) stop("Name a product: ", paste(names(cfg$era5$products), collapse = ", "))
products <- if (args[1] %in% c("core", "all")) unlist(cfg$era5[[args[1]]]) else strsplit(args[1], ",")[[1]]
bad <- setdiff(products, names(cfg$era5$products))
if (length(bad) > 0) stop("Unknown ERA5 product(s): ", paste(bad, collapse = ", "))
years <- if (length(args) >= 3) as.integer(args[2]):as.integer(args[3]) else NULL
month <- if (length(args) >= 4) as.integer(args[4]) else NULL

host <- Sys.info()[["nodename"]]
span <- if (is.null(years)) paste0(cfg$era5$start_year, "-latest") else paste(range(years), collapse = "-")
era5_log("Start on ", host, ": ", paste(products, collapse = ","), "; ", span)
notify(sprintf("Started on %s: %s, %s", host, paste(products, collapse = ","), span),
       title = "ERA5 download started", tags = "arrow_down", important = TRUE)
t0 <- Sys.time()
tryCatch({
  for (p in products) {
    if (!is.null(month)) {
      for (g in names(cfg$era5$products[[p]]$groups)) get_era5_month(p, g, years[1], month)
    } else {
      failed <- get_era5_range(p, years = years)
    }
    nf <- if (is.null(month)) length(failed) else 0
    era5_log("Finished ", p, " ", span, if (nf > 0) sprintf(" (%d months failed; rerun to retry)", nf) else "")
    notify(sprintf("Finished %s %s on %s%s", p, span, host,
                   if (nf > 0) sprintf("; %d months failed, rerun to retry", nf) else ""),
           title = "ERA5 download: product done", tags = if (nf > 0) "warning" else "white_check_mark",
           important = TRUE)
  }
}, error = function(e) {
  era5_log("STOPPED: ", conditionMessage(e))
  notify(sprintf("Stopped on %s: %s", host, conditionMessage(e)),
         title = "ERA5 download ERROR", priority = "high", tags = "rotating_light")
  stop(e)
})
hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
era5_log("All done in ", hrs, " h")
notify(sprintf("All done on %s in %s h: %s, %s", host, hrs, paste(products, collapse = ","), span),
       title = "ERA5 download complete", tags = "tada", important = TRUE)
