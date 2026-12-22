#!/usr/bin/env Rscript
# Season definitions, data steps (R/build_seasons.R; settings in seasons.yml), e.g. on nimbus:
#   Rscript R/run_seasons.R            # everything that is not done yet
#   Rscript R/run_seasons.R test       # 3 recent years of each daily dataset, to check the files and timing
#   Rscript R/run_seasons.R dates      # only each year's dates, after editing seasons.yml (seconds)
#   Rscript R/run_seasons.R fresh      # redo everything
# Then render the page: quarto render analyses/01_season_definitions.qmd
# Safe to run next to downloads: one process, one file in memory at a time. Reruns do only what is new.

args <- commandArgs(trailingOnly = TRUE)
setwd(here::here())
source(here::here("R/build_seasons.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "dates", "fresh")) stop("Unknown step '", what, "'. Use nothing, test, dates or fresh.")
terra::terraOptions(progress = 0, memmax = 1)

if (what == "test") {
  t0 <- Sys.time(); n <- 0
  a <- season_settings()
  for (key in names(a$datasets)) if (a$datasets[[key]]$kind == "daily_nc") for (var in names(a$datasets[[key]]$vars)) {
    f <- season_files(key, var)
    if (!nrow(f)) { season_log(key, " ", var, ": no files here"); next }
    for (i in utils::tail(seq_len(nrow(f)), 3)) {
      r <- terra::rast(f$file[i]); d <- file_dates(r, f$year[i]); v <- read_daily_matrix(f$file[i], r); n <- n + 1
      season_log(sprintf("%s %s %d: %d days, %d cells, %.1f to %.1f, %.1f%% missing", key, var, f$year[i], length(d),
                         nrow(v), min(v, na.rm = TRUE), max(v, na.rm = TRUE), 100 * mean(is.na(v))))
    }
  }
  for (key in names(a$datasets)) if (a$datasets[[key]]$kind == "fires") {
    x <- read_season_fires(key); season_log(key, ": ", if (is.null(x)) "not here" else paste(nrow(x), "fires in the study area"))
  }
  s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  season_log(sprintf("%d files in %.0f s", n, s))
} else {
  tryCatch({
    if (what != "dates") { build_season_zones(overwrite = what == "fresh"); build_season_cells(overwrite = what == "fresh") }
    else build_season_onset()
    build_season_dates()
  }, error = function(e) {
    notify(conditionMessage(e), title = "Seasons run stopped", priority = "high")
    stop(e)
  })
  season_log("Done. Results are in ", seasons_dir())
  if (what != "dates") notify("Now render analyses/01_season_definitions.qmd", title = "Seasons run done", important = TRUE)
}
