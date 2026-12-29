# Shared by R/check_synoptic.R and R/check_raws.R: how complete each station's record is, which stations have
# enough years for normals, how well they cover the study area, and the combined station list.

source(here::here("R/setup.R"))
for (p in c("data.table", "R.utils", "ggplot2", "sf")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
}
suppressPackageStartupMessages(library(data.table))

THIN_PCT <- 75   # below this a station-year is flagged as thin (our choice)

# Stations for normals (confirmed by Mike 2026-12-29): wind, temperature and humidity together in at least THIN_PCT of
# the hours, in at least NORMALS_MIN_YEARS of these years. Judged for whole years and for each calendar
# month, because a year can pass while missing a whole season. Months are UTC months.
NORMALS_YEARS <- 2014:2025
NORMALS_MIN_YEARS <- 10

hour_index <- function(utc) {   # hours since 1970 from "2024-06-15T13:05:00Z"
  as.integer(as.Date(substr(utc, 1, 10))) * 24L + as.integer(substr(utc, 12, 13))
}
day_index <- function(d) as.integer(as.Date(d)) * 24L

# Files of one station in year order: list(f, yrs)
station_files <- function(dir, pattern) {
  f <- list.files(dir, pattern = pattern, full.names = TRUE)
  f <- f[!grepl("\\.part\\.csv\\.gz$", f)]
  yrs <- as.integer(sub(".*_([0-9]{4})\\.csv\\.gz$", "\\1", f))
  list(f = f[order(yrs)], yrs = sort(yrs))
}

# assess(row) for every station, in parallel where possible: list(years, months)
assess_all <- function(st, assess, cores = max(1L, min(4L, parallel::detectCores() - 1L))) {
  one <- function(i) tryCatch(assess(st[i, ]), error = function(e) paste(st$stid[i], conditionMessage(e)))
  res <- if (.Platform$OS.type == "windows") lapply(seq_len(nrow(st)), one) else
    parallel::mclapply(seq_len(nrow(st)), one, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) !is.null(r) && !is.list(r), logical(1))
  if (any(bad)) stop("could not check: ", paste(unlist(res[bad]), collapse = "; "))
  sy <- rbindlist(lapply(res, `[[`, "years")); sm <- rbindlist(lapply(res, `[[`, "months"))
  if (nrow(sy) == 0) stop("no station files found")
  sy[, thin := is.na(pct_wind) | pct_wind < THIN_PCT]
  list(years = sy, months = sm)
}

# Completeness of one station. x = list with one element per file: rows, first / last (hours since 1970), hours
# (list wind, temp, rh of hours with a value), minutes (median interval), early (optional). start / end =
# first and last hour of the station's record. Returns list(years, months).
assess_station <- function(row, f, yrs, x, start, end) {
  years <- rbindlist(lapply(seq_along(x), function(i) {
    s <- x[[i]]; y <- yrs[i]
    y0 <- day_index(sprintf("%d-01-01", y)); y1 <- day_index(sprintf("%d-12-31", y)) + 23L
    # The current year ends when its file was written
    a <- max(y0, start); b <- min(y1, end, as.integer(as.numeric(file.mtime(f[i])) %/% 3600))
    n <- max(b - a + 1L, 0L)
    pct <- function(h) if (n == 0) NA_real_ else round(100 * sum(h >= a & h <= b) / n, 1)
    w <- sort(s$hours$wind)
    data.table(stid = row$stid, name = row$name, network = row$network, year = y, rows = s$rows, hours_in_record = n,
               pct_wind = pct(w), pct_temp = pct(s$hours$temp), pct_rh = pct(s$hours$rh),
               pct_all3 = pct(Reduce(intersect, s$hours)),
               pct_wind_of_year = round(100 * length(w) / (y1 - y0 + 1), 1),
               longest_gap_days = if (n == 0) NA_real_ else round(max(diff(c(a - 1L, w[w >= a & w <= b], b + 1L)) - 1L) / 24, 1),
               minutes_between = s$minutes %||% NA_real_, rows_before_listed_start = s$early %||% 0L)
  }))
  # Months are judged against the whole calendar month; months after the file was written are left out
  months <- rbindlist(lapply(seq_along(x), function(i) {
    m0 <- as.Date(sprintf("%d-%02d-01", yrs[i], 1:12)); m1 <- c(m0[-1], as.Date(sprintf("%d-01-01", yrs[i] + 1)))
    all3 <- Reduce(intersect, x[[i]]$hours)
    n <- vapply(1:12, function(m) sum(all3 >= day_index(m0[m]) & all3 < day_index(m1[m])), 0L)
    data.table(stid = row$stid, name = row$name, network = row$network, year = yrs[i], month = 1:12,
               pct_all3 = round(100 * n / (day_index(m1) - day_index(m0)), 1))[m0 <= as.Date(file.mtime(f[i]))]
  }))
  list(years = years, months = months)
}

# Write the tables and heatmaps for one source to out; returns list(stations, normals)
write_completeness <- function(res, out, note) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  sy <- res$years; sm <- res$months
  this <- as.integer(format(Sys.time(), "%Y", tz = "UTC"))
  stations <- sy[, .(first_year = min(year), last_year = max(year), years = .N, empty_years = sum(rows == 0),
                     thin_years = sum(thin),
                     # years complete enough on a whole-calendar-year basis, as normals need
                     full_years = sum(pct_wind_of_year >= THIN_PCT & year < this),
                     pct_wind = round(sum(pct_wind * hours_in_record, na.rm = TRUE) / sum(hours_in_record), 1),
                     pct_all3 = round(sum(pct_all3 * hours_in_record, na.rm = TRUE) / sum(hours_in_record), 1),
                     longest_gap_days = max(longest_gap_days, na.rm = TRUE)),
                 by = .(stid, name, network)]
  fwrite(sy, file.path(out, "station_years.csv"))
  fwrite(sm, file.path(out, "station_months.csv"))
  fwrite(stations, file.path(out, "stations.csv"))
  norm <- screen_normals(sy, sm)
  fwrite(norm, file.path(out, "normals_stations.csv"))
  plot_completeness(sy, file.path(out, "completeness.pdf"), note)
  list(stations = stations, normals = norm)
}

# Per station: years (of NORMALS_YEARS) that pass on the whole year, and years that pass in each month
screen_normals <- function(sy, sm) {
  hours <- function(y) 24 * as.integer(as.Date(sprintf("%d-01-01", y + 1)) - as.Date(sprintf("%d-01-01", y)))
  a <- sy[, .(years_ok = sum(pct_all3 * hours_in_record / hours(year) >= THIN_PCT & year %in% NORMALS_YEARS, na.rm = TRUE)),
          by = .(stid, name, network)]
  m <- sm[, .(ok = sum(pct_all3 >= THIN_PCT & year %in% NORMALS_YEARS)), by = .(stid, month)]
  w <- dcast(m, stid ~ factor(month.abb[month], levels = month.abb), value.var = "ok", fill = 0L, drop = FALSE)
  a <- a[w, on = "stid"]
  mm <- as.matrix(a[, month.abb, with = FALSE])
  a[, `:=`(months_ok = rowSums(mm >= NORMALS_MIN_YEARS),
           short_months = apply(mm < NORMALS_MIN_YEARS, 1, function(z) paste(month.abb[z], collapse = " ")))]
  a[, `:=`(pass_years = years_ok >= NORMALS_MIN_YEARS, pass_months = months_ok == 12L)]
  a[order(network, stid)]
}

report_normals <- function(norm) {
  cat(sprintf("\nStations for normals: wind, temperature and humidity in %d%% of hours, in %d or more of %d-%d\n",
              THIN_PCT, NORMALS_MIN_YEARS, min(NORMALS_YEARS), max(NORMALS_YEARS)))
  print(as.data.frame(norm[, .(stations = .N, pass_whole_years = sum(pass_years), pass_every_month = sum(pass_months),
                               pass_both = sum(pass_years & pass_months)), by = network]), row.names = FALSE)
  drop <- norm[pass_years & !pass_months, .(network, stid, name = substr(name, 1, 30), years_ok, short_months)]
  if (nrow(drop)) { cat("\nPass on whole years but short in some months:\n"); print(as.data.frame(drop), row.names = FALSE) }
  cat("\nStations with enough years, by month:\n")
  print(vapply(month.abb, function(m) sum(norm[[m]] >= NORMALS_MIN_YEARS), 0L))
}

# How far the study area is from the nearest station, on a 5 km grid. sets = named list of data frames with
# longitude and latitude.
report_coverage <- function(sets, cfg) {
  area <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(area)) { cat("\nNo study area file here, so no coverage table\n"); return(invisible(NULL)) }
  area <- sf::st_union(sf::st_make_valid(sf::st_transform(area, 5070)))
  g <- sf::st_make_grid(area, cellsize = 5000, what = "centers")
  g <- g[lengths(sf::st_intersects(g, area)) > 0]
  km_to <- function(d) {
    p <- sf::st_transform(sf::st_as_sf(d, coords = c("longitude", "latitude"), crs = 4326), 5070)
    apply(matrix(as.numeric(sf::st_distance(g, p)), nrow = length(g)), 1, min) / 1000
  }
  cat("\nStudy area by distance to the nearest station:\n")
  print(do.call(rbind, lapply(names(sets), function(n) {
    if (nrow(sets[[n]]) == 0) return(data.frame(set = n, stations = 0, median_km = NA, pct_within_25km = 0, pct_within_50km = 0))
    k <- km_to(sets[[n]])
    data.frame(set = n, stations = nrow(sets[[n]]), median_km = round(stats::median(k)),
               pct_within_25km = round(100 * mean(k <= 25)), pct_within_50km = round(100 * mean(k <= 50)))
  })), row.names = FALSE)
}

plot_completeness <- function(sy, file, note) {
  library(ggplot2)
  grDevices::pdf(file, width = 11, height = 8.5)
  on.exit(grDevices::dev.off())
  for (n in sort(unique(sy$network))) {
    d <- sy[network == n]
    d[, label := factor(paste(stid, substr(name, 1, 30)), levels = rev(sort(unique(paste(stid, substr(name, 1, 30))))))]
    print(ggplot(d, aes(year, label, fill = pct_wind)) + geom_tile(colour = "white", linewidth = 0.1) +
            scale_fill_viridis_c(limits = c(0, 100), name = "% of hours") +
            scale_x_continuous(limits = range(sy$year) + c(-0.5, 0.5), oob = scales::oob_keep) +
            labs(x = NULL, y = NULL, title = paste0(n, ": hours with a wind report"),
                 subtitle = paste("Share of the hours in the station's record each year.", note)) +
            theme_minimal(base_size = 10) + theme(axis.text.y = element_text(size = 6)))
  }
}

# Combined list of stations for normals, from the last check of each source (R/check_synoptic.R and
# R/check_raws.R), written to <processed_dir>/station_list/normals_stations.csv. INTERNAL USE: it holds
# results from Synoptic data (see R/check_synoptic.R). Column use:
#   core          passes on whole years and in every month
#   some months   passes on whole years only: use it just in the months that have enough years
# Both sources follow the same siting rule: within synoptic: buffer_km of the exploratory study area and at or
# below synoptic: max_elevation_ft (config.yml).
build_station_list <- function(cfg = load_config()) {
  read <- function(source, st) {
    f <- file.path(cfg$processed_dir, paste0(tolower(source), "_check"), "normals_stations.csv")
    if (!file.exists(f)) { cat("\nNo ", source, " check yet (", basename(dirname(f)), "), so it is not in the list\n", sep = ""); return(NULL) }
    n <- fread(f, colClasses = list(character = c("stid", "short_months")))
    s <- as.data.table(st)[, .(stid, latitude, longitude, elevation_ft, km_to_study_area, keep)]
    n <- s[n, on = "stid"]
    n[, `:=`(source = source, use = fifelse(pass_years & pass_months, "core",
                                            fifelse(pass_years & months_ok > 0, "some months", NA_character_)))]
    n[, c("source", "stid", "name", "network", "latitude", "longitude", "elevation_ft", "km_to_study_area", "use",
          "years_ok", "short_months", month.abb, "keep"), with = FALSE]
  }
  syn <- data_path("synoptic", "stations_all.csv")
  a <- rbind(read("RAWS", raws_station_table(cfg)),
             if (file.exists(syn)) read("Synoptic", utils::read.csv(syn, stringsAsFactors = FALSE)))
  a <- a[keep == TRUE & !is.na(use)][, keep := NULL]
  out <- file.path(cfg$processed_dir, "station_list", "normals_stations.csv")
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  fwrite(a, out)
  cat("\nCombined station list:\n")
  print(as.data.frame(a[, .(core = sum(use == "core"), some_months = sum(use == "some months")), by = source]), row.names = FALSE)
  xy <- c("longitude", "latitude")
  g <- function(k) as.data.frame(a)[k, xy]
  report_coverage(list(`RAWS core` = g(a$source == "RAWS" & a$use == "core"),
                       `Synoptic core` = g(a$source == "Synoptic" & a$use == "core"),
                       `Both, core` = g(a$use == "core"),
                       `Both, core and some months` = g(rep(TRUE, nrow(a)))), cfg)
  cat("\nWritten to ", out, " (internal use only)\n", sep = "")
  invisible(a)
}

# RAWS stations with the columns the screen needs, and keep = inside the siting rule
raws_station_table <- function(cfg = load_config()) {
  st <- utils::read.csv(data_path("raws", "stations.csv"), colClasses = c(station_id = "character"), stringsAsFactors = FALSE)
  el <- suppressWarnings(as.numeric(st$elevation))
  # FEMS does not state the unit. The box has stations well above 5,000 ft, so if no value passes 3,600 it is metres
  metres <- any(!is.na(el)) && max(el, na.rm = TRUE) < 3600
  area <- study_area_sf("exploratory", cfg = cfg)
  if (is.null(area)) stop("Study area file not found: ", study_area_file("exploratory", cfg = cfg))
  pts <- sf::st_transform(sf::st_as_sf(st, coords = c("longitude", "latitude"), crs = 4326), 5070)
  area <- sf::st_union(sf::st_make_valid(sf::st_transform(area, 5070)))
  out <- data.frame(stid = st$station_id, name = st$station_name, network = "RAWS",
                    latitude = st$latitude, longitude = st$longitude,
                    elevation_ft = round(if (metres) el / 0.3048 else el),
                    km_to_study_area = round(as.numeric(sf::st_distance(pts, area)[, 1]) / 1000, 1))
  out$keep <- out$km_to_study_area <= cfg$synoptic$buffer_km &
    (is.na(out$elevation_ft) | out$elevation_ft <= cfg$synoptic$max_elevation_ft)
  attr(out, "elevation_unit") <- if (metres) "metres (converted to feet)" else "feet"
  out
}
