#!/usr/bin/env Rscript
# Fuel growth, leftover fuel, and where RAP and RPMS agree, at 30 m (R/build_fuel_summary.R; settings: config.yml fuel_summary).
# On the ThinkStation (heavy, reads RAP and RPMS from the share):
#   Rscript R/run_fuel_summary.R test      # the method on made-up numbers, then a few real tiles against the 4 km copies; times the full run
#   Rscript R/run_fuel_summary.R           # the whole study area; finished tiles are kept, so it can be stopped and run again
#   Rscript R/run_fuel_summary.R fresh     # redo everything
# Long run: tmux new -s fuel 'Rscript R/run_fuel_summary.R 2>&1 | tee -a fuel_summary_run.log'

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/build_fuel_summary.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh")) stop("Unknown step '", what, "'. Use nothing, test or fresh.")
cfg <- load_config(); s <- fuel_settings(cfg)

# The matrix calculations against R's own functions, and how often unrelated products would seem to agree
test_method <- function(n = 2000) {
  set.seed(1); X <- matrix(stats::rpois(n * 30, 60), n); X[sample(length(X), 3000)] <- NA
  Y <- matrix(stats::rpois(n * 10, 6), n); Z <- Y + matrix(stats::rpois(n * 10, 4), n); Z[sample(length(Z), 500)] <- NA
  q <- t(apply(X, 1, stats::quantile, c(0.5, 0.1, 0.9), na.rm = TRUE)); r <- vapply(seq_len(n), function(i) suppressWarnings(stats::cor(Y[i, ], Z[i, ], method = "spearman", use = "complete.obs")), 0)
  A <- matrix(stats::rnorm(5e4 * 10), ncol = 10); B <- matrix(stats::rnorm(5e4 * 10), ncol = 10)
  c(quantiles = max(abs(row_quantile(X, c(0.5, 0.1, 0.9)) - q)), rank_r = max(abs(row_rank_r(Y, Z) - r), na.rm = TRUE), by_chance = mean(row_rank_r(A, B) >= s$agree_r))
}

# 4 km averages against the 4 km copies, which were made in another way: cells that lie well inside the tiles and have no screened pixels
against_4km <- function(out) {
  cl <- fread(file.path(out, "cells_4km.csv")); g <- geo_prism_grid(cfg); big <- cl[pixels >= 0.98 * max(pixels) & excluded == 0]
  one <- function(d, key, file, pick, cells) {
    f <- data_path(key, sprintf(file, sort(unique(d$year))), cfg = cfg); ok <- file.exists(f); if (!any(ok)) return(NULL)
    rbindlist(lapply(which(ok), function(i) { r <- terra::rast(f[i]); y <- sort(unique(d$year))[i]; x <- d[year == y & cell %in% cells]
      v <- as.matrix(terra::extract(r, terra::xyFromCell(g, x$cell))); data.table(ours = x$value, copy = pick(v), full = v[, "valid_frac"]) }))[full >= 0.98]
  }
  grow <- fread(file.path(out, "growth_4km.csv"))[, .(cell, year, value = annual + perennial)]; comp <- fread(file.path(out, "compare_4km.csv"))[, .(cell, year, value = rpms, pixels)]
  clean <- cl[s1 + s2 >= 0.98 * pixels]$cell
  list(RAP = one(grow, "rap_4km", "rap_production_4km_%d.tif", function(v) v[, "AFG"] + v[, "PFG"], big$cell),
       RPMS = one(comp, "rpms_4km", "rpms_ppa_4km_%d_annual.tif", function(v) v[, 1], intersect(big$cell, clean)))
}

if (what == "test") {
  cat("\n1. The calculations on made-up numbers\n"); m <- test_method()
  cat(sprintf("Largest difference from R's own quantile() %.1e and cor() %.1e; unrelated products would seem to agree at %.1f%% of pixels\n", m[1], m[2], 100 * m[3]))
  ok <- all(m[1:2] < 1e-9) && m[3] < 0.06
  p <- fuel_inputs(cfg); all <- fuel_tiles(p, cfg); full <- all[all$inside > 0.99, ]; if (!nrow(full)) full <- all[order(-all$inside), ][1, ]
  t <- full[order(full$col), ][unique(round(seq(1, nrow(full), length.out = 3))), ]
  cat("\n2. ", nrow(t), " of ", nrow(all), " real tiles, RAP ", min(p$years), "-", max(p$years), " and RPMS ", paste(range(s$reference_years), collapse = "-"), "\n", sep = "")
  out <- fuel_file("test", cfg = cfg); unlink(out, recursive = TRUE); t0 <- Sys.time(); build_fuel_summary(t, out_dir = out, cfg = cfg)
  min <- as.numeric(difftime(Sys.time(), t0, units = "mins")); d <- read_fuel_4km(out, cfg); cl <- fread(file.path(out, "cells_4km.csv"))
  y <- d[!is.na(growth), .(growth = round(weighted.mean(growth, pixels)), `% of cells with more growth than usual` = round(100 * mean(pct > 100 * s$usual_range[2], na.rm = TRUE))), keyby = year]
  print(as.data.frame(y[year >= max(year) - 9]), row.names = FALSE)
  st <- colSums(cl[, paste0("s", 1:5), with = FALSE]); cat("\nAgreement of RAP and RPMS, percent of pixels:\n"); print(data.frame(status = fuel_status, percent = round(100 * st / sum(st), 1)), row.names = FALSE, right = FALSE)
  cat("\n3. Our 4 km averages against the 4 km copies\n"); a <- against_4km(out)
  for (k in names(a)) { x <- a[[k]]
    if (is.null(x) || nrow(x) < 20) { cat(k, ": not enough cells to compare (copy missing, or too few cells without screened pixels)\n", sep = ""); next }
    off <- abs(x$ours - x$copy) / pmax(x$copy, 50); good <- stats::cor(x$ours, x$copy) > 0.995 && stats::median(off) < 0.02; ok <- ok && good
    cat(sprintf("%s: %d cell-years, r %.4f, typical difference %.1f%%: %s\n", k, nrow(x), stats::cor(x$ours, x$copy), 100 * stats::median(off), if (good) "good" else "NOT GOOD")) }
  whole <- all(rowSums(cl[, paste0("s", 1:5), with = FALSE]) == cl$pixels); ok <- ok && whole; cat("Every pixel has one status:", if (whole) "yes" else "NO", "\n")
  unlink(out, recursive = TRUE); nw <- fuel_workers(s, nrow(all))
  cat(sprintf("\nThe tiles took %.1f min, %d at a time. The full run does %d at a time: allow up to about %.0f min.\n", min, fuel_workers(s, nrow(t)), nw, 2 * min * ceiling(nrow(all) / nw) + 10))
  cat(if (ok) "TEST PASSED\n" else "TEST FAILED: stop here and send Claude everything above\n")
} else {
  host <- Sys.info()[["nodename"]]; t0 <- Sys.time()
  notify(paste("Started on", host), title = "Fuel summaries started", important = TRUE)
  tryCatch(build_fuel_summary(fresh = what == "fresh", cfg = cfg),
           error = function(e) { notify(conditionMessage(e), title = "Fuel summaries stopped", priority = "high"); stop(e) })
  fuel_log(sprintf("Done in %.0f min. Results: %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), fuel_file(cfg = cfg)))
  notify("Now copy the results to the ThinkCentre", title = "Fuel summaries done", important = TRUE)
}
