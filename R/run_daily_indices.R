#!/usr/bin/env Rscript
# Growth days, growth memory, drying clock and rain rhythm on the PRISM grid (R/build_daily_indices.R; settings:
# config.yml daily_indices), e.g. on nimbus:
#   Rscript R/run_daily_indices.R test     # the first three years, then deleted: checks the files and times the full run
#   Rscript R/run_daily_indices.R          # everything, or nothing if it is up to date
#   Rscript R/run_daily_indices.R fresh    # redo everything
# Long run: tmux new -s daily 'Rscript R/run_daily_indices.R 2>&1 | tee -a daily_run.log'
# Then render the page: quarto render catalog/daily_indices.qmd

args <- commandArgs(trailingOnly = TRUE)
setwd(here::here())
source(here::here("R/build_daily_indices.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh")) stop("Unknown step '", what, "'. Use nothing, test or fresh.")
terra::terraOptions(progress = 0)

test_daily <- function() {
  all_years <- daily_sources()$ppt$year
  out <- data_path("daily_indices", "test"); unlink(out, recursive = TRUE); on.exit(unlink(out, recursive = TRUE))
  t0 <- Sys.time()
  build_daily_indices(overwrite = TRUE, years = head(all_years, 3), out_dir = out)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  y <- head(all_years, 3)[3]
  for (n in names(daily_grids)) {
    f <- file.path(out, n, sprintf("%s_%d.nc", n, y)); r <- terra::rast(f); v <- read_daily_matrix(f, r)
    land <- rowSums(!is.na(v)) > 0; q <- stats::quantile(v, c(0, .5, 1), na.rm = TRUE)
    cat(sprintf("%-14s %d: lowest %.0f, middle %.0f, highest %.0f %s; %.1f%% of days missing\n", n, y, q[1], q[2], q[3], daily_grids[[n]]$units, 100 * mean(is.na(v[land, ]))))
  }
  z <- utils::read.csv(file.path(out, "zones", "rain_rhythm.csv")); z <- z[z$zone == "Study area" & z$season_year == y, ]
  print(z[c("season", "season_year", "total", "soaks", "biggest_share", "middle", "longest_gap")], row.names = FALSE)
  gb <- sum(file.size(list.files(out, recursive = TRUE, full.names = TRUE))) / 1024^3 * length(all_years) / 3
  cat(sprintf("Three years took %.1f min: about %.0f min for all %d years\n", mins, mins * length(all_years) / 3, length(all_years)))
  cat(check_space(gb * 1.2, data_path("daily_indices"), "Space for the full run"), "\n", sep = "")
}

if (what == "test") {
  test_daily()
} else {
  t0 <- Sys.time()
  made <- tryCatch(build_daily_indices(overwrite = what == "fresh"), error = function(e) {
    notify(conditionMessage(e), title = "Daily indices stopped", priority = "high"); stop(e)
  })
  if (made) {
    drought_log(sprintf("Done in %.0f min. Results are in %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), data_path("daily_indices")))
    notify("Now render catalog/daily_indices.qmd", title = "Daily indices done", important = TRUE)
  }
}
