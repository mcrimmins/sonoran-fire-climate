#!/usr/bin/env Rscript
# Fire weather hours per day (heat, low humidity and wind together) and how long they last, from hourly ERA5-Land
# (R/build_fire_weather.R; settings: config.yml fire_weather). Heavy: run it on the ThinkStation, which reads ERA5 from the share.
#   Rscript R/run_fire_weather.R test     # one year: checks the method and the files, times the full run, keeps nothing
#   Rscript R/run_fire_weather.R          # everything new or changed; it can be stopped, and a rerun continues where it was
#   Rscript R/run_fire_weather.R fresh    # days and cutoffs again, from the working copy of the hourly values
# Long run: tmux new -s firewx 'Rscript R/run_fire_weather.R 2>&1 | tee -a fire_weather_run.log'
# Then: tools/send_results.sh fire_weather, and publish on the ThinkCentre (docs/workflow.md)

args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("here", quietly = TRUE)) stop("Install the 'here' package first")
setwd(here::here())
source(here::here("R/build_fire_weather.R"))
what <- if (length(args)) args[1] else "all"
if (!what %in% c("all", "test", "fresh")) stop("Unknown step '", what, "'. Use nothing, test or fresh.")
terra::terraOptions(progress = 0)

# Made-up hours with many spells, some over midnight and past the last day, and one missing hour: spells worked out a
# second way, cell by cell with rle(), must be the same
test_spells <- function() {
  set.seed(1); nd <- 30; pad <- 48; nc <- 200; n <- 1 + nd * 24 + pad
  f <- t(vapply(seq_len(nc), function(i) { r <- rep(rep(c(FALSE, TRUE), n), 1 + stats::rgeom(2 * n, 0.15)); r[seq_len(n)] }, logical(n)))
  f[1, 300] <- NA
  a <- day_spells(f, nd); longest <- start <- matrix(NA_integer_, nc, nd)
  for (i in seq_len(nc)) {
    r <- rle(ifelse(is.na(f[i, ]), 2, f[i, ])); first <- cumsum(c(1, r$lengths))[seq_along(r$lengths)]; h <- which(r$values == 1 & first > 1)
    lost <- h[h < length(r$values)]; lost <- lost[r$values[lost + 1] == 2]; miss <- c((first[lost] - 2) %/% 24 + 1, (which(is.na(f[i, ])) - 2) %/% 24 + 1)
    for (d in seq_len(nd)) { k <- h[(first[h] - 2) %/% 24 + 1 == d]
      longest[i, d] <- if (d %in% miss) NA else max(0, r$lengths[k]); if (!d %in% miss && length(k)) start[i, d] <- (first[k][which.max(r$lengths[k])] - 2) %% 24 }
  }
  identical(a$longest * 1, longest * 1) && identical(a$start * 1, start * 1)
}
# Cutoffs and ranks against quantiles and ranks worked out directly
test_ranks <- function() {
  set.seed(2); x <- matrix(round(stats::rgamma(5 * 4000, 2, 0.5), 2), 5); b <- fw_bins$wind
  n <- t(apply(x, 1, function(v) tabulate(fw_bin(v, b), b[["n"]]))); q <- count_quantile(n, 0.75, b)
  ok1 <- all(abs(q - apply(x, 1, stats::quantile, 0.75, type = 1)) <= b[["step"]])
  d <- rep(1:365, 4); y <- x[, seq_along(d)]; ref <- rep(c(TRUE, TRUE, TRUE, FALSE), each = 365); r <- rank_for_season(y, d, ref, 7)
  p <- c(3, 400, 1000, 1460); direct <- vapply(p, function(j) { g <- abs(d - d[j]); k <- ref & pmin(g, 365 - g) <= 7; 100 * (rowMeans(y[, k] < y[, j]) + 0.5 * rowMeans(y[, k] == y[, j])) }, numeric(5))
  ok1 && max(abs(r[, p] - direct)) < 1e-6
}

test_fire_weather <- function() {
  a <- test_spells(); b <- test_ranks()
  cat("Made-up data: spells", if (a) "good" else "WRONG", "| cutoffs and ranks", if (b) "good" else "WRONG", "\n")
  cfg <- load_config(); files <- era5_file_table(); files <- files[files$product == "land" & files$group == "instant", ]
  year <- 2020; months <- seq(as.Date("2019-12-01"), as.Date("2021-01-01"), by = "month"); months <- months[months %in% files$month]
  cfg$fire_weather$normal_years <- list(year, year)                      # cutoffs from this year alone, only for the test
  dir <- data_path("fire_weather", "test_hours"); out <- data_path("fire_weather", "test"); unlink(c(dir, out), recursive = TRUE); on.exit(unlink(c(dir, out), recursive = TRUE))
  t0 <- Sys.time(); info <- build_fire_weather(months = months, cfg = cfg, dir = dir, out = out); min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  s <- fw_settings(cfg); cut <- info$cutoffs
  cat(sprintf("\n%d, study area (%d cells). Cutoffs of the middle cell: hot %.1f C, dry %.0f%% humidity, windy %.1f m/s, strong wind %.1f m/s\n", year, info$cells[[1]],
              stats::median(cut[, 1]), stats::median(cut[, 2]), stats::median(cut[, 3]), stats::median(cut[, 4])))
  d <- utils::read.csv(file.path(out, "zones", "daily.csv")); d <- d[d$region == "Study area" & substr(d$date, 1, 4) == year, ]
  cols <- c("hot_hours", "dry_hours", "windy_hours", "fwx_hours", "dry_wind_hours", "fwx_strong_hours", "dry_wind_strong_hours"); m <- rowsum(d[cols], substr(d$date, 6, 7)); print(round(rbind(m, year = colSums(m)), 1))
  # every condition is a subset of the simpler ones, in every cell and on every day
  g <- lapply(setNames(names(fire_weather_grids), names(fire_weather_grids)), function(n) read_daily_matrix(fire_weather_file(n, year, out))); le <- function(x, y) all(g[[x]] <= g[[y]], na.rm = TRUE)
  ok3 <- le("fwx_hours", "dry_wind_hours") && le("dry_wind_hours", "dry_hours") && le("dry_wind_hours", "windy_hours") && le("fwx_hours", "hot_hours") && le("fwx_strong_hours", "fwx_hours") && le("fwx_strong_hours", "dry_wind_strong_hours") &&
    all(is.na(g$fwx_start) == (g$fwx_spell == 0), na.rm = TRUE) && max(g$fwx_hours, na.rm = TRUE) <= 24
  cat("Hours and spells fit together:", if (ok3) "yes" else "NO", "\n")
  # the working copy against the finished ERA5 summaries, which were made by other code
  f <- data_path("era5_summary", "zones", "land_daily.csv"); ok4 <- TRUE
  if (!file.exists(f)) cat("No ERA5 summaries on this machine, so the hourly values were not compared with them\n") else {
    z <- utils::read.csv(f); z <- z[z$region == "Study area" & substr(z$date, 1, 4) == year, ]; y <- local_year(year, s$utc_offset); n <- length(y$days) * 24; cells <- era5_grid(files$path[1])$zones[[1]]
    mine <- data.frame(date = format(y$days), tmax = col_means(by_day(read_hours("temp", y$from, n, dir), "max"), cells), rhmin = col_means(by_day(read_hours("rh", y$from, n, dir), "min"), cells),
                       windmax = col_means(by_day(read_hours("wind", y$from, n, dir), "max"), cells)); z <- z[match(mine$date, z$date), ]
    dif <- vapply(c("tmax", "rhmin", "windmax"), function(v) max(abs(mine[[v]] - z[[v]]), na.rm = TRUE), 0); ok4 <- sum(!is.na(z$tmax)) > 300 && all(dif < 0.02)
    cat(sprintf("Largest difference from the ERA5 summaries on any day: temperature %.4f C, humidity %.4f%%, wind %.4f m/s: %s\n", dif[1], dif[2], dif[3], if (ok4) "good" else "NOT GOOD"))
  }
  all <- length(unique(files$month)); here_n <- fw_workers(s, length(months)); full_n <- fw_workers(s, all)
  cat(sprintf("%d months took %.1f min with %d at a time. Allow up to about %.0f min for all %d months with %d at a time, more if the share is the limit\n", length(months), min, here_n, max(min, min * all / length(months) * here_n / full_n * 1.3), all, full_n))
  one <- file.size(fw_hours_file(as.Date("2020-07-01"), "bin", dir)); cat(check_space(all * one / 1024^3 + 2, data_path("fire_weather"), "Space for the full run"), "\n")
  cat(if (a && b && ok3 && ok4 && info$lost == 0 && info$odd == 0) "TEST PASSED\n" else "TEST FAILED: stop here and send Claude everything above\n")
}

if (what == "test") {
  test_fire_weather()
} else {
  t0 <- Sys.time(); notify(paste("Started on", Sys.info()[["nodename"]]), title = "Hourly fire weather started", important = TRUE)
  tryCatch(build_fire_weather(overwrite = what == "fresh"), error = function(e) { notify(conditionMessage(e), title = "Hourly fire weather stopped", priority = "high"); stop(e) })
  era5_say(sprintf("Done in %.0f min. Results: %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), data_path("fire_weather")))
  notify("Now copy the results to the ThinkCentre", title = "Hourly fire weather done", important = TRUE)
}
