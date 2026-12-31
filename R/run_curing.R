#!/usr/bin/env Rscript
# Spring curing dates from MODIS NDVI (R/build_curing.R; settings: config.yml curing).
# On the ThinkStation (heavy, reads the NDVI from the share):
#   Rscript R/run_curing.R test      # a strip across the study area, every year: checks the files and the method, times the full run
#   Rscript R/run_curing.R           # every fire year; finished years are skipped, so it can be stopped and run again
#   Rscript R/run_curing.R fresh     # redo everything
# On the ThinkCentre, once the results are copied there (light):
#   Rscript R/run_curing.R check     # comparison with the USGS weekly green and cured maps, for analyses/06
# Long run: tmux new -s curing 'Rscript R/run_curing.R 2>&1 | tee -a curing_run.log'

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/build_curing.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh", "check")) stop("Unknown step '", what, "'. Use nothing, test, fresh or check.")
cfg <- load_config(); s <- cfg$curing

# Made-up curves with a known half-cured day, and curves that are only noise
test_method <- function(n = 3000) {
  set.seed(1); w <- curing_window(2020, s); st <- seq(min(w$nodes) - 8, max(w$nodes) - 2, by = 8); m <- length(st)
  try_one <- function(amount, noise = 0.01) {
    day <- sweep(matrix(sample(0:15, n * m, TRUE), n), 2, st, "+")
    up <- stats::runif(n, -10, 40); half <- stats::runif(n, 75, 140); wd <- stats::runif(n, 5, 12); days <- min(w$nodes):w$end
    curve <- function(d) 0.12 + amount / (1 + exp(-(d - up) / 8)) / (1 + exp((d - half) / wd))
    known <- vapply(seq_len(n), function(i) { v <- 0.12 + amount / (1 + exp(-(days - up[i]) / 8)) / (1 + exp((days - half[i]) / wd[i])); if (amount == 0) NA else max(days[v > (max(v) + 0.12) / 2]) + 0.5 }, 0)
    z <- curve(day) + matrix(stats::rnorm(n * m, 0, noise), n); wt <- matrix((stats::runif(n * m) > 0.1) * 1, n)
    r <- curing_dates(fit_curves(day, z, wt, w$nodes, s), day, wt, w, rep(0.12, n), s); e <- r[, "half_day"] - known
    data.frame(rise = amount, dated = mean(r[, 1] == 1), days_late = stats::median(e, na.rm = TRUE), typical_miss = mean(abs(e), na.rm = TRUE), within_14_days = mean(abs(e) <= 14, na.rm = TRUE))
  }
  do.call(rbind, lapply(c(0, 0.03, 0.05, 0.1, 0.2), try_one))
}

# Every pixel of every cell has exactly one status
one_status <- function(a) all(abs(a$dated + a$little + a$not_cured + a$unclear + a$excluded - 1) < 3e-4)

if (what == "check") {
  build_curing_check(cfg = cfg)
  message("Now render the page: quarto render analyses/06_spring_curing.qmd")
} else if (what == "test") {
  cat("\n1. Made-up curves with known dates (NDVI noise 0.01). A rise of 0 is noise only and should hardly ever be dated:\n")
  t1 <- test_method(); print(t1, digits = 2, row.names = FALSE)
  ok <- t1$dated[1] < 0.05 && all(abs(t1$days_late[t1$rise >= 0.05]) < 3) && all(t1$within_14_days[t1$rise >= 0.05] > 0.8)
  years <- curing_years(cfg); cat("\n2. A strip of real data,", length(years), "fire years:", paste(range(years), collapse = "-"), "\n")
  all <- (2001:max(years)); if (length(setdiff(all, years))) cat("Missing or incomplete years:", setdiff(all, years), "\n")
  out <- curing_file("test", cfg = cfg); unlink(out, recursive = TRUE)
  t0 <- Sys.time(); build_curing(rows = c(801, 64), out_dir = out, cfg = cfg); min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  a <- read_curing_4km(out, cfg); a <- data.table::as.data.table(a)
  v <- a[, list(dated = sum(pixels * dated), little = sum(pixels * little), not_cured = sum(pixels * not_cured), unclear = sum(pixels * unclear), farm_town = sum(pixels * excluded), n = sum(pixels),
                half = stats::median(half_day, na.rm = TRUE)), by = fire_year]
  b <- a[, list(total = sum(pixels)), by = fire_year]
  print(data.frame(fire_year = v$fire_year, round(100 * as.data.frame(v)[c("dated", "little", "not_cured", "unclear", "farm_town")] / v$n), half_cured = format(as.Date(paste0(v$fire_year, "-01-01")) + v$half - 1, "%b %d")), row.names = FALSE)
  cat("(percent of pixels, and the middle half-cured date)\n")
  unlink(out, recursive = TRUE)
  cat(sprintf("\nThe strip took %.1f min. Allow up to %.1f h for the full run.\n", min, min * 27 / 60))
  same <- all(b$total == b$total[1])
  whole <- one_status(a)                                          # shares are stored to 4 decimals, so five of them add up to 1 +/- 0.00025
  cat("Made-up curves:", if (ok) "good" else "NOT GOOD", "| same pixels every year:", if (same) "yes" else paste("NO,", paste(range(b$total), collapse = " to ")),
      "| every pixel has one status:", if (whole) "yes" else "NO", "\n")
  cat(if (ok && same && whole) "TEST PASSED\n" else "TEST FAILED: stop here and send Claude everything above\n")
} else {
  host <- Sys.info()[["nodename"]]; t0 <- Sys.time()
  notify(paste("Started on", host), title = "Spring curing dates started", important = TRUE)
  tryCatch(build_curing(fresh = what == "fresh", cfg = cfg),
           error = function(e) { notify(conditionMessage(e), title = "Spring curing dates stopped", priority = "high"); stop(e) })
  curing_log(sprintf("Done in %.0f min. Results: %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), curing_file(cfg = cfg)))
  notify("Now copy the results to the ThinkCentre", title = "Spring curing dates done", important = TRUE)
}
