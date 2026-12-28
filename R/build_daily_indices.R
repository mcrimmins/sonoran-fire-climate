# Growth days, growth memory, the drying clock and rain rhythm for every PRISM 4 km cell (settings: config.yml
# daily_indices). Run with R/run_daily_indices.R. The formulas are in R/daily_indices.R.
#
# Inputs: PRISM rain and minimum temperature, and gridMET grass reference evapotranspiration (pet) interpolated to
# PRISM's cells, as for SPEI. (The stations in analyses/04 have only temperature, so evaporation is estimated there.)
#
# Output, in data_path("daily_indices"):
#   <index>/<index>_<year>.nc                          a value for every day and cell
#     growth_days     growth days added up since the start of the fire year (days)
#     growth_memory   growth days with older ones fading (days)
#     drying_clock    evapotranspiration added up since the soil last dried out (mm)
#   rain_rhythm/rain_rhythm_<measure>_<season>.nc      a value for every season year and cell: total, soaks,
#                                                      biggest_share, middle, longest_gap, germination (cool season only)
#   zones/<index>.csv, zones/rain_rhythm.csv           means over the study area and its parts
#   settings.txt                                       what the files were made with; a change there redoes them
#
# For fires or other points: daily_index_at(lon, lat, date) and rain_rhythm_at(lon, lat, season, season_year).
#
# Years are worked through one after another, each starting from the last day of the one before, so memory use stays
# small (about 2 GB) and there are no temporary files.

source(here::here("R/build_drought.R"))      # yearly_files(), bilinear_weights(), write_drought_nc(), daily_values_at()
source(here::here("R/daily_indices.R"))

daily_grids <- list(
  growth_days   = list(units = "days", scale = 0.02, label = "Growth days since the start of the fire year"),
  growth_memory = list(units = "days", scale = 0.02, label = "Growth days with older ones fading"),
  drying_clock  = list(units = "mm", scale = 0.5, label = "Reference evapotranspiration added up since the soil last dried out"))
rhythm_measures <- list(
  total         = list(units = "mm", scale = 0.1, label = "Rain of the season"),
  soaks         = list(units = "1", scale = 1, label = "Number of soaking spells"),
  biggest_share = list(units = "1", scale = 0.001, label = "Share of the season's rain in its biggest spell"),
  middle        = list(units = "days", scale = 1, label = "Day of the season by which half the rain had fallen"),
  longest_gap   = list(units = "days", scale = 1, label = "Longest run of days without a soaking spell"),
  germination   = list(units = "days", scale = 1, label = "Day of the season of the first germinating rain"))
memory_spin_up <- 730          # days before growth memory is trusted: it starts from nothing

daily_index_file <- function(name, year) data_path("daily_indices", name, sprintf("%s_%d.nc", name, as.integer(year)))
rhythm_file <- function(measure, season) data_path("daily_indices", "rain_rhythm", sprintf("rain_rhythm_%s_%s.nc", measure, season))
# Germinating rain only means something in the season its dates end in
germination_season <- function(s) as.character(season_of(as.Date(paste0("2001-", s$germinate_dates[2]))))

daily_sources <- function(years = NULL) {
  src <- list(ppt = yearly_files("prism", "ppt", years), tmin = yearly_files("prism", "tmin", years), pet = yearly_files("gridmet", "pet", years))
  y <- Reduce(intersect, lapply(src, `[[`, "year"))
  if (!length(y)) stop("Rain, minimum temperature and evapotranspiration have no year in common")
  lapply(src, function(d) d[d$year %in% y, ])
}

# One year of one variable, cells x days, for the days asked for. Days left out of the file, and cells without a value on
# a day, are filled so that one gap doesn't end the running sums: no rain, otherwise the value of the day before.
read_filled <- function(file, var, year, days, cells, wt = NULL, before = NULL) {
  r <- terra::rast(file); d <- file_dates(r, year)
  m <- read_daily_matrix(file, r)
  m <- if (is.null(wt)) m[cells, , drop = FALSE] else bilinear_apply(m, wt, cells)
  gap <- format(days[!days %in% d])
  if (length(gap)) drought_log(var, " ", year, ": ", length(gap), " day(s) missing from the file and filled: ", paste(utils::head(gap, 5), collapse = ", "))
  m <- m[, match(days, d), drop = FALSE]
  for (j in which(colSums(is.na(m)) > 0)) {
    i <- is.na(m[, j])
    m[i, j] <- if (var == "ppt") 0 else if (j > 1) m[i, j - 1] else if (!is.null(before)) before[i] else NA
  }
  m
}

daily_stamp <- function(src, s) {
  v <- load_seasons()
  c(paste("soil_mm:", s$soil_mm), paste("wet_ramp:", paste(s$wet_ramp, collapse = " ")), paste("tmin_ramp:", paste(s$tmin_ramp, collapse = " ")),
    paste("fade_days:", s$fade_days), paste("soak_mm:", s$soak_mm),
    paste("germination:", s$germinate_mm, "mm,", paste(s$germinate_dates, collapse = " to ")),
    paste("seasons:", paste(v$table$key, v$table$start, collapse = ", "), "- fire year", v$fire_year_start),
    paste("years:", min(src$ppt$year), "to", max(src$ppt$year)))
}

# out_dir and years are for the test; the full run uses the dataset's folder and every year
build_daily_indices <- function(overwrite = FALSE, years = NULL, out_dir = data_path("daily_indices")) {
  s <- daily_settings(); src <- daily_sources(years); yrs <- src$ppt$year
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  stamp <- daily_stamp(src, s); sf <- file.path(out_dir, "settings.txt")
  bnd <- c(study_area_file("exploratory"), vapply(c(4000, 3000), function(k) study_area_file("official", k), ""))
  if (!overwrite && file.exists(sf) && identical(readLines(sf), stamp) &&
      file.mtime(sf) >= max(file.mtime(c(src$ppt$file, src$tmin$file, src$pet$file, bnd[file.exists(bnd)])))) {
    drought_log("Daily indices are up to date"); return(invisible(FALSE))
  }
  unlink(sf)                                           # written last, so an interrupted run starts over

  k <- drought_cells(src, Inf); grid <- k$grid; cells <- k$cells
  drought_log(length(cells), " cells, ", min(yrs), " to ", max(yrs))
  wt <- bilinear_weights(terra::rast(src$pet$file[1]), grid)
  pet_ext <- as.vector(terra::ext(terra::rast(src$pet$file[1])))
  zc <- season_zone_cells(grid)
  zones_of <- function(m) lapply(zc, function(z) colMeans(m[z, , drop = FALSE], na.rm = TRUE))
  whole <- function(m) { a <- matrix(NA_real_, terra::ncell(grid), ncol(m)); a[cells, ] <- m; a }
  save <- function(m, dates, file, name, def) write_drought_nc(whole(m), grid, dates, file.path(out_dir, file), name, def$label, def$units, def$scale)

  seasons <- season_windows((min(yrs)):(max(yrs) + 1)); gs <- germination_season(s)
  state <- list(wet = numeric(length(cells)), growth = rep(NA_real_, length(cells)), memory = numeric(length(cells)), clock = rep(NA_real_, length(cells)))
  day0 <- as.Date(sprintf("%d-01-01", yrs[1])); zone_rows <- list(); rhythm <- list(); last <- NULL; keep_p <- NULL; keep_d <- as.Date(character())
  for (i in seq_along(yrs)) {
    y <- yrs[i]
    ends <- lapply(src, function(d) max(file_dates(terra::rast(d$file[i]), y)))
    days <- seq(as.Date(sprintf("%d-01-01", y)), if (i < length(yrs)) as.Date(sprintf("%d-12-31", y)) else do.call(min, ends), by = "day")
    for (v in c("ppt", "tmin")) if (!isTRUE(terra::compareGeom(terra::rast(src[[v]]$file[i]), grid, crs = FALSE, stopOnError = FALSE)))
      stop("PRISM grid changed in ", basename(src[[v]]$file[i]))
    if (!isTRUE(all.equal(as.vector(terra::ext(terra::rast(src$pet$file[i]))), pet_ext, tolerance = 1e-7))) stop("gridMET grid changed in ", basename(src$pet$file[i]))
    p <- read_filled(src$ppt$file[i], "ppt", y, days, cells)
    tn <- read_filled(src$tmin$file[i], "tmin", y, days, cells, before = last$tmin)
    e <- read_filled(src$pet$file[i], "pet", y, days, cells, wt, before = last$pet)
    n <- length(days); last <- list(tmin = tn[, n], pet = e[, n])

    wet <- soil_wetness(p, e, s$soil_mm, state$wet)
    g <- growth_days(wet, tn, s)
    x <- list(growth_days = growth_so_far(g, days, state$growth), growth_memory = growth_memory(g, s$fade_days, state$memory),
              drying_clock = drying_clock(wet, e, s$wet_ramp[1], state$clock))     # no value until the soil has been wet once
    state <- list(wet = wet[, n], growth = x$growth_days[, n], memory = x$growth_memory[, n], clock = x$drying_clock[, n])
    x$growth_memory[, days < day0 + memory_spin_up] <- NA
    for (nm in names(x)) {
      save(x[[nm]], days, sprintf("%s/%s_%d.nc", nm, nm, y), nm, daily_grids[[nm]])
      z <- zones_of(whole(x[[nm]]))
      zone_rows[[nm]] <- c(zone_rows[[nm]], lapply(names(z), function(a) data.frame(date = format(days), zone = a, mean = round(z[[a]], 3))))
    }

    # rain rhythm of the seasons that end in these days
    p2 <- cbind(keep_p, p); d2 <- c(keep_d, days)
    for (j in which(seasons$end %in% days & seasons$start >= min(d2))) {
      u <- which(d2 >= seasons$start[j] & d2 <= seasons$end[j])
      rhythm[[as.character(seasons$season[j])]][[as.character(seasons$season_year[j])]] <- season_rhythm(p2[, u, drop = FALSE], d2[u], s)
    }
    keep_p <- p; keep_d <- days
    drought_log(y, " done")
  }
  drought_log("Writing rain rhythm")
  rz <- list()
  for (sn in names(rhythm)) {
    r <- rhythm[[sn]]; yy <- as.integer(names(r)); end <- seasons$end[match(paste(sn, yy), paste(seasons$season, seasons$season_year))]
    z <- data.frame(season = sn, season_year = rep(yy, each = length(zc)), zone = names(zc))
    for (ms in setdiff(names(rhythm_measures), if (sn != gs) "germination")) {
      m <- vapply(r, function(a) a[, ms], numeric(length(cells)))
      save(m, end, sprintf("rain_rhythm/rain_rhythm_%s_%s.nc", ms, sn), paste0("rain_rhythm_", ms), rhythm_measures[[ms]])
      a <- whole(m)
      z[[ms]] <- round(as.vector(t(vapply(zc, function(i) colMeans(a[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(m)))) |> matrix(length(zc))), 3)
      if (ms == "germination") z$germination_share <- round(as.vector(matrix(t(vapply(zc, function(i) colMeans(!is.na(a[i, , drop = FALSE])), numeric(ncol(m)))), length(zc))), 3)
    }
    rz[[sn]] <- z
  }
  dir.create(file.path(out_dir, "zones"), showWarnings = FALSE)
  for (nm in names(zone_rows)) utils::write.csv(do.call(rbind, zone_rows[[nm]]), file.path(out_dir, "zones", paste0(nm, ".csv")), row.names = FALSE)
  if (length(rz)) utils::write.csv(dplyr::bind_rows(rz), file.path(out_dir, "zones", "rain_rhythm.csv"), row.names = FALSE)
  writeLines(stamp, sf)
  write_data_readme(out_dir, "Growth days, growth memory, drying clock and rain rhythm, PRISM 4 km grid", "derived: PRISM ppt and tmin, gridMET pet",
                    paste(stamp, collapse = "; "), call = "R/run_daily_indices.R",
                    notes = "Daily: one NetCDF per index and year; a day's value uses only that day and earlier ones. Rain rhythm: one NetCDF per measure and season, one layer per season year. 'Growth' is weather that suits growth, not measured plants.")
  invisible(TRUE)
}

# ---- Reading the results ---------------------------------------------------------------------------------

# Values at points and dates, one row per point. days_before works as in drought_at().
daily_index_at <- function(lon, lat, date, names = base::names(daily_grids), days_before = 1)
  daily_values_at("daily_indices", names, lon, lat, as.Date(date) - days_before)

# Rain rhythm at points: one season (key in seasons.yml) and season year per point; one column per measure.
# The latest season that was over before a fire: see finished_season().
rain_rhythm_at <- function(lon, lat, season, season_year) {
  if (length(season) == 1) season <- rep(season, length(lon))
  if (length(lat) != length(lon) || length(season) != length(lon) || length(season_year) != length(lon)) stop("lon, lat, season and season_year must have the same length")
  out <- as.data.frame(matrix(NA_real_, length(lon), length(rhythm_measures), dimnames = list(NULL, names(rhythm_measures))))
  for (sn in unique(season)) for (ms in names(rhythm_measures)) {
    f <- rhythm_file(ms, sn); if (!file.exists(f)) next
    r <- terra::rast(f); i <- which(season == sn)
    m <- as.matrix(terra::extract(r, terra::cellFromXY(r, cbind(lon[i], lat[i]))))
    j <- match(season_year[i], as.integer(format(as.Date(terra::time(r)), "%Y")))      # layers are dated by the season's last day
    out[[ms]][i] <- m[cbind(seq_along(i), j)]
  }
  out
}

# Season year of the latest season of this kind that had ended before each date
finished_season <- function(date, season) {
  date <- as.Date(date); w <- season_windows((min(as.integer(format(date, "%Y"))) - 2):max(as.integer(format(date, "%Y"))))
  w <- w[w$season == season, ]
  w$season_year[findInterval(as.numeric(date) - 1, as.numeric(w$end))]
}

# Means over the zones: read_daily_zones("growth_memory") or read_daily_zones("rain_rhythm")
read_daily_zones <- function(name) {
  f <- data_path("daily_indices", "zones", paste0(name, ".csv"))
  if (!file.exists(f)) return(NULL)
  z <- utils::read.csv(f, stringsAsFactors = FALSE); if (!is.null(z$date)) z$date <- as.Date(z$date); z
}
