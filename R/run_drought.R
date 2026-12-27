#!/usr/bin/env Rscript
# Daily SPI, SPEI and EDDI on the PRISM grid (R/build_drought.R; settings: config.yml drought:), e.g. on nimbus:
#   Rscript R/run_drought.R test     # one block of cells: checks the files, times it, estimates the full run
#   Rscript R/run_drought.R          # everything, or nothing if it is up to date
#   Rscript R/run_drought.R fresh    # redo everything
# Long run: tmux new -s drought 'Rscript R/run_drought.R 2>&1 | tee -a drought_run.log'
# Then render the page: quarto render catalog/drought.qmd

args <- commandArgs(trailingOnly = TRUE)
setwd(here::here())
source(here::here("R/build_drought.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh")) stop("Unknown step '", what, "'. Use nothing, test or fresh.")
terra::terraOptions(progress = 0)

# One block, in the middle of the study area, every index and window
test_drought <- function() {
  s <- drought_settings()
  src <- drought_sources()
  for (v in names(src)) drought_log(v, ": ", min(src[[v]]$year), " to ", max(src[[v]]$year))
  k <- drought_cells(src, s$block_cells)
  mid <- season_zone_cells(k$grid)[["Study area"]]
  b <- which.max(vapply(k$blocks, function(x) sum(x %in% mid), 0))
  scratch <- drought_scratch(s, "scratch_test")
  unlink(scratch, recursive = TRUE); on.exit(unlink(scratch, recursive = TRUE))
  check_space(drought_space(src, s, length(k$blocks[[b]]))[["scratch"]], dirname(scratch), "Space for the test")

  t0 <- proc.time()[["elapsed"]]
  k <- drought_blocks(k, src, scratch, only = b)
  t1 <- proc.time()[["elapsed"]]
  drought_block(b, k, s, scratch)
  t2 <- proc.time()[["elapsed"]]
  n <- length(k$blocks[[b]])
  dates <- list(spi = k$ppt, spei = drought_spei_days(k), eddi = k$pet)
  for (ix in s$indices) for (w in s$windows) {
    v <- readBin(scratch_file(scratch, drought_name(ix, w), b), "integer", n * length(dates[[ix]]), size = 2)
    d <- rep(dates[[ix]], each = n); y <- as.integer(format(dates[[ix]], "%Y"))
    keep <- rep(y >= s$baseline_years[1] & y <= s$baseline_years[2], each = n) & v != missing_int
    cat(sprintf("%-10s mean %5.2f, sd %4.2f in the baseline (should be near 0 and 1); %4.1f%% missing\n", drought_name(ix, w),
                mean(v[keep]) / 1000, stats::sd(v[keep]) / 1000, 100 * mean(v[d >= min(d) + w] == missing_int)))
  }
  many <- length(k$blocks) * mean(lengths(k$blocks)) / n             # the full run, in blocks of this size
  read <- (t1 - t0 - k$block_seconds + k$block_seconds * many) / 60; one <- (t2 - t1) / 60
  cat(sprintf("Reading and cutting %.1f min, one block %.1f min, %d blocks, %d at a time: about %.0f min for the full run, plus writing\n",
              read, one, length(k$blocks), s$workers, read + 1.3 * one * many / s$workers))
  cat(check_full_space(src, s, k), "\n", sep = "")
}

if (what == "test") {
  test_drought()
} else {
  t0 <- Sys.time()
  made <- tryCatch(build_drought(overwrite = what == "fresh"), error = function(e) {
    notify(conditionMessage(e), title = "Drought indices stopped", priority = "high"); stop(e)
  })
  if (made) {
    drought_log(sprintf("Done in %.0f min. Results are in %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), data_path("drought")))
    notify("Now render catalog/drought.qmd", title = "Drought indices done", important = TRUE)
  }
}
