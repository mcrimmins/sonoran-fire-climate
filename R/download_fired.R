# FIRED (Fire Event Delineation, Earth Lab, CU Boulder): MODIS burned-area pixels (MCD64A1, ~500 m)
# grouped into fire events, with one polygon per event and day. This is how large fires grew day by
# day, to line up with hourly weather. Not a record of all fires: small and light burns are missed.
#
# Three steps:
#   1. get_fired()         clips the hand-saved zip (below) to the download box, into datasets:
#                          fired (raw):
#        fired_daily_studybox.gpkg     one polygon per event and day burned
#        fired_events_studybox.gpkg    one polygon per event
#   2. check_fired_mtbs()  measures FIRED against the MTBS perimeters and writes, to datasets:
#                          fired_growth (processed):
#        fired_mtbs_check.csv   one row per MTBS wildfire: found or not, share of the perimeter
#                               FIRED burned, start date difference, number of FIRED events
#        fired_mtbs_days.csv    one row per MTBS wildfire and day: acres burned, running total
#   3. fired_check_summary()  the check by fire size (also on the catalog page)
#
# How fires are matched: FIRED events have no names, and one fire can be split into several events.
# So event ids are ignored. Every daily polygon that overlaps an MTBS perimeter, dated from
# days_before the MTBS ignition to days_after it (or to 10 days after FPA FOD containment, if
# later), counts toward that fire. Ground burned on two dates counts on the first.
#
# Dates are the day MODIS saw the ground change, which can trail the burning by a day or more under
# smoke or cloud. Treat single-day growth as approximate.
#
# Version: Nov 2001 - Mar 2021 (July 2021 release, MCD64A1 v006; events joined within 5 pixels and 11
# days). The newer US release (to July 2024, https://scholar.colorado.edu/concern/datasets/fx719p11c)
# has whole-fire polygons only (checked 2026-12-22), although its README says daily ones are included.
#
# Source: Balch et al. (2020) Remote Sensing 12(21):3498, https://doi.org/10.3390/rs12213498
#   Data: https://scholar.colorado.edu/concern/datasets/d504rm74m (CC BY 4.0)
#
# Before the first run, save fired_conus-ak_nov2001-march2021.zip (240 MB, the first file on the data
# page) into the datasets: fired folder. CU Scholar refuses downloads from scripts.
#
# Check on the real files (2026-12-22): 97 of 117 MTBS wildfires in the study area found; for those, 65%
# start within a day of the MTBS date, 92% within 3 days. Moving the dates a year either way matches 3-9% by chance.
#
# Usage (needs mtbs_fires.gpkg from R/download_mtbs.R for the check):
#   source("R/download_fired.R")
#   get_fired()
#   check_fired_mtbs()   # about 3 minutes

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})

ac_per_m2 <- 1 / 4046.8564224
modis_sinu <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +a=6371007.181 +b=6371007.181 +units=m +no_defs"

# Read one layer, keeping whole polygons that touch the download box.
fired_read_clipped <- function(file, box_4326) {
  crs <- sf::st_crs(sf::st_layers(file)$crs[[1]])
  no_crs <- is.na(crs)
  if (no_crs) {
    warning(basename(file), " has no coordinate system; assuming the MODIS sinusoidal grid", call. = FALSE)
    crs <- sf::st_crs(modis_sinu)
  }
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
  # Box edges get extra points first: they are curved lines on the MODIS grid
  box <- sf::st_segmentize(sf::st_set_crs(box_4326, NA), 0.1) |> sf::st_set_crs(4326) |> sf::st_transform(crs)
  x <- sf::st_read(file, wkt_filter = sf::st_as_text(box), quiet = TRUE)
  if (no_crs) sf::st_crs(x) <- crs
  names(x)[names(x) != attr(x, "sf_column")] <- tolower(names(x)[names(x) != attr(x, "sf_column")])
  x[lengths(suppressMessages(sf::st_intersects(x, box))) > 0, ]
}

get_fired <- function() {
  cfg <- load_config()
  out_dir <- data_path("fired", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(out_dir, cfg$fired$file)
  if (!file.exists(archive)) stop("Save ", cfg$fired$file, " from ", cfg$fired$page, " into ", out_dir, " first")
  message("Unpacking ", basename(archive), " (", round(file.size(archive) / 1e6), " MB)")
  ex <- file.path(out_dir, "unpacked.part")
  unlink(ex, recursive = TRUE); dir.create(ex)
  on.exit(unlink(ex, recursive = TRUE), add = TRUE)
  members <- utils::unzip(archive, list = TRUE)$Name
  utils::unzip(archive, files = grep("\\.gpkg$", members, value = TRUE), exdir = ex)

  b <- cfg$bbox
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, ymin = b$ymin, xmax = b$xmax, ymax = b$ymax), crs = 4326))
  for (what in c("events", "daily")) {
    f <- list.files(ex, pattern = paste0(what, ".*\\.gpkg$"), recursive = TRUE, full.names = TRUE)
    if (length(f) != 1) stop(length(f), " ", what, " layers in ", basename(archive))
    x <- fired_read_clipped(f, box)
    if (nrow(x) == 0) stop(basename(f), ": no polygons in the download box")
    message(what, ": ", nrow(x), " polygons in the download box\n  fields: ", paste(names(x), collapse = ", "))
    sf::st_write(x, file.path(out_dir, paste0("fired_", what, "_studybox.gpkg")), layer = paste0("fired_", what),
                 delete_dsn = TRUE, quiet = TRUE)
    if (what == "daily") dates <- range(as.Date(x$date))
  }
  write_data_readme(
    out_dir, dataset = "FIRED fire events and daily growth, US and Alaska", source_url = cfg$fired$page,
    version = paste0(cfg$fired$file, "; burn dates in the box ", dates[1], " to ", dates[2]),
    call = "R/download_fired.R :: get_fired()",
    notes = paste0("Whole polygons touching the box ", paste(unlist(b), collapse = ", "), ".\n",
                   "Limitations: ~500 m pixels (about 53 acres), so small and light burns are missed; includes ",
                   "farm and prescribed burning; dates are when MODIS saw the change, not when it burned."))
  invisible(out_dir)
}

fired_daily <- function(cfg = load_config()) {
  f <- data_path("fired", "fired_daily_studybox.gpkg", cfg = cfg)
  if (!file.exists(f)) stop("Run get_fired() first")
  x <- sf::st_read(f, quiet = TRUE)
  if (!all(c("id", "date") %in% names(x))) stop("daily layer lacks id or date; it has: ", paste(names(x), collapse = ", "))
  sf::st_sf(id = x$id, date = as.Date(x$date), geometry = sf::st_geometry(x)) |>
    sf::st_transform(5070) |> sf::st_make_valid()
}

# Acres of one MTBS perimeter burned by day. days = matched daily polygons, any order.
fired_growth_one <- function(perimeter, days) {
  done <- NULL
  out <- lapply(sort(unique(days$date)), function(d) {
    today <- sf::st_union(sf::st_geometry(days)[days$date == d])
    new <- if (is.null(done)) today else sf::st_difference(today, done)
    done <<- if (is.null(done)) today else sf::st_union(done, today)
    inside <- if (length(new)) sf::st_intersection(new, perimeter) else new
    data.frame(date = d, acres = sum(as.numeric(sf::st_area(inside))) * ac_per_m2,
               acres_outside = (sum(as.numeric(sf::st_area(new))) - sum(as.numeric(sf::st_area(inside)))) * ac_per_m2)
  })
  bind_rows(out)
}

check_fired_mtbs <- function(write = TRUE) {
  cfg <- load_config()
  before <- cfg$fired$days_before; after <- cfg$fired$days_after
  daily <- fired_daily(cfg)
  span <- range(daily$date)
  mfile <- data_path("mtbs_fires", "mtbs_fires.gpkg", cfg = cfg)
  if (!file.exists(mfile)) stop("Run source('R/download_mtbs.R'); get_mtbs(); build_mtbs_fires() first")
  m <- sf::st_read(mfile, quiet = TRUE) |> sf::st_transform(5070) |> sf::st_make_valid()
  m$ig_date <- as.Date(m$ig_date)
  # Several polygons under one Event_ID are one fire
  if (anyDuplicated(m$event_id)) {
    g <- lapply(split(sf::st_geometry(m), m$event_id), sf::st_union)
    m <- m[!duplicated(m$event_id), ]
    sf::st_geometry(m) <- sf::st_sfc(lapply(g[m$event_id], `[[`, 1), crs = 5070)
  }
  # Only fires whose whole window lies inside the FIRED record, so a miss is a real miss
  m <- m[m$incid_type %in% "Wildfire" & !is.na(m$ig_date) &
           m$ig_date - before >= span[1] & m$ig_date + after <= span[2], ]
  if (nrow(m) == 0) stop("no MTBS wildfires fall inside the FIRED period ", span[1], " to ", span[2])
  message(nrow(m), " MTBS wildfires with their whole window inside ", span[1], " to ", span[2])
  end <- m$ig_date + after
  if ("fod_cont_date" %in% names(m)) end <- pmax(end, as.Date(m$fod_cont_date) + 10, na.rm = TRUE)

  hits <- sf::st_intersects(m, daily)
  days <- list()
  fires <- lapply(seq_len(nrow(m)), function(i) {
    d <- daily[hits[[i]], ]
    d <- d[d$date >= m$ig_date[i] - before & d$date <= end[i], ]
    size <- as.numeric(sf::st_area(m[i, ])) * ac_per_m2
    row <- data.frame(event_id = m$event_id[i], fire_name = m$fire_name[i], ig_date = m$ig_date[i], mtbs_acres = size,
                      found = FALSE, n_events = 0L, n_days = 0L)
    if (nrow(d) == 0) return(row)
    g <- fired_growth_one(sf::st_geometry(m)[i], d)
    g <- g[g$acres > 0, ]
    if (nrow(g) == 0) return(row)
    g$total_acres <- cumsum(g$acres)
    total <- sum(g$acres)
    days[[i]] <<- cbind(event_id = m$event_id[i], fire_name = m$fire_name[i], g,
                        share_of_fire = g$acres / size)
    at <- function(p) as.integer(g$date[which(g$total_acres >= p * total * (1 - 1e-9))[1]] - g$date[1]) + 1L
    row$found <- TRUE
    row$n_events <- length(unique(d$id))
    row$n_days <- nrow(g)
    cbind(row, fired_acres = total, share_mapped = total / size, acres_outside = sum(g$acres_outside),
          first_date = min(g$date), last_date = max(g$date), start_diff_days = as.integer(min(g$date) - m$ig_date[i]),
          days_to_half = at(0.5), days_to_90pct = at(0.9),
          biggest_day = g$date[which.max(g$acres)], biggest_day_acres = max(g$acres))
  })
  fires <- bind_rows(fires)
  flags <- intersect(c("in_exploratory", "in_official_4000", "in_official_3000", "fod_cause"), names(m))
  fires <- cbind(fires, sf::st_drop_geometry(m)[flags])
  days <- bind_rows(days)
  if (write) {
    out_dir <- data_path("fired_growth", cfg = cfg)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(fires, file.path(out_dir, "fired_mtbs_check.csv"), row.names = FALSE)
    utils::write.csv(days, file.path(out_dir, "fired_mtbs_days.csv"), row.names = FALSE)
    message("Wrote ", nrow(fires), " fires and ", nrow(days), " fire-days to ", out_dir)
    print(fired_check_summary(fires), row.names = FALSE)
  }
  invisible(list(fires = fires, days = days))
}

# The check by MTBS fire size. Medians are over the fires FIRED found.
fired_check_summary <- function(fires) {
  lv <- c("< 1,000", "1,000-5,000", "5,000-10,000", "10,000-50,000", "> 50,000")
  fires$size_ac <- cut(fires$mtbs_acres, c(0, 1000, 5000, 10000, 50000, Inf), labels = lv)
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  fires |> group_by(size_ac) |>
    summarise(fires = n(), pct_found = round(100 * mean(found)), found = sum(found),
              median_pct_mapped = round(100 * med(share_mapped)),
              median_start_diff_days = med(start_diff_days),
              pct_start_within_3_days = round(100 * mean(abs(start_diff_days) <= 3, na.rm = TRUE)),
              median_days_burning = med(ifelse(n_days > 0, n_days, NA)),
              pct_split = round(100 * mean(n_events[n_events > 0] > 1)), .groups = "drop") |>
    as.data.frame()
}
