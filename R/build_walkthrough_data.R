# Cut the small data files that the walkthroughs of the data sources read (walkthroughs/data_*.R, R/walkthrough_data.R).
# Run on the ThinkCentre, which has the data. tools/share_walkthrough_data.sh runs this and uploads the files.
#
#   Rscript R/build_walkthrough_data.R                  # all of them
#   Rscript R/build_walkthrough_data.R fire_records     # only these
#
# One file per walkthrough, in <datasets: walkthroughs>. The files are public: shareable sources only, never Synoptic.

source(here::here("R/setup.R"))
suppressPackageStartupMessages(library(sf))
invisible(sf::sf_proj_network(FALSE))   # see R/geo_common.R

# ---- Fire records ----

# Outlines as lon and lat columns with an empty row between rings, which lines() and polygon() draw as they are
outline <- function(g, simplify_m) {
  g <- sf::st_transform(sf::st_simplify(sf::st_transform(sf::st_geometry(g), 5070), dTolerance = simplify_m, preserveTopology = TRUE), 4326)
  xy <- as.data.frame(sf::st_coordinates(sf::st_cast(sf::st_combine(g), "MULTIPOLYGON")))
  rings <- split(xy[c("X", "Y")], interaction(xy[grep("^L", names(xy))], drop = TRUE))
  out <- do.call(rbind, lapply(rings, function(r) rbind(as.matrix(r), c(NA, NA))))
  data.frame(lon = round(out[, 1], 4), lat = round(out[, 2], 4), row.names = NULL)
}

build_fire_records <- function(cfg = load_config()) {
  source(here::here("R/download_mtbs.R"))
  area <- sf::st_union(study_area_sf("exploratory", cfg = cfg))

  # FPA FOD: every fire that started in the study area. Only fires of 100 acres or more keep their name.
  x <- sf::st_read(data_path("fpa_fod", "fpa_fod_studybox.gpkg", cfg = cfg), quiet = TRUE)
  x <- x[lengths(sf::st_intersects(sf::st_transform(x, 5070), area)) > 0, ]
  xy <- sf::st_coordinates(sf::st_transform(x, 4326))
  col <- function(name) { v <- mtbs_col(x, name); if (all(is.na(v))) warning("FPA FOD has no values in ", name, call. = FALSE); v }
  cause <- col("NWCG_CAUSE_CLASSIFICATION")
  fires <- data.frame(
    fod_id = col("FOD_ID"), discovered = as.Date(col("DISCOVERY_DATE")), time = as.character(col("DISCOVERY_TIME")),
    contained = as.Date(col("CONT_DATE")), acres = as.numeric(col("FIRE_SIZE")),
    cause = ifelse(grepl("natural", cause, TRUE), "Lightning", ifelse(grepl("human", cause, TRUE), "Human", "Unknown")),
    cause_detail = as.character(col("NWCG_GENERAL_CAUSE")), agency = as.character(col("NWCG_REPORTING_AGENCY")),
    reported_by = as.character(col("SOURCE_REPORTING_UNIT_NAME")), system = as.character(col("SOURCE_SYSTEM")),
    name = as.character(col("FIRE_NAME")), mtbs_id = toupper(trimws(as.character(col("MTBS_ID")))),
    lon = round(xy[, 1], 5), lat = round(xy[, 2], 5), stringsAsFactors = FALSE)
  fires$name[fires$acres < 100] <- NA
  fires <- fires[order(fires$discovered, fires$fod_id), ]
  row.names(fires) <- NULL

  # MTBS: every large fire that touches the study area, kept whole
  m <- read_mtbs_fires(cfg)
  m <- m[m$in_exploratory %in% TRUE, ]
  keep <- c("event_id", "fire_name", "incid_type", "ig_date", "acres", "acres_in_exploratory", "edge_group",
            "fod_discovery_date", "fod_cause", "fod_size_ac")
  large <- as.data.frame(sf::st_drop_geometry(m))[intersect(keep, names(m))]
  shapes <- lapply(seq_len(nrow(m)), function(i) outline(m[i, ], 200))
  names(shapes) <- m$event_id

  # ICS-209 status reports (1999-2020) and FIRED daily growth (2001-2021) of those fires
  ics <- utils::read.csv(data_path("ics209_fires", "ics209_fires.csv", cfg = cfg))
  ids <- strsplit(ifelse(is.na(ics$mtbs_ids), "", ics$mtbs_ids), ";")
  one <- data.frame(incident_id = rep(ics$incident_id, lengths(ids)), event_id = unlist(ids))
  one <- one[one$event_id %in% large$event_id, ]
  r <- utils::read.csv(data_path("ics209_fires", "ics209_reports.csv", cfg = cfg))
  reports <- merge(one, r[c("incident_id", "report_time", "acres", "pct_contained", "personnel", "personnel_published",
                            "acres_suspect", "growth_ac")], by = "incident_id")
  reports <- reports[order(reports$event_id, reports$report_time), ]
  row.names(reports) <- NULL
  d <- utils::read.csv(data_path("fired_growth", "fired_mtbs_days.csv", cfg = cfg))
  days <- d[d$event_id %in% large$event_id, c("event_id", "date", "acres", "total_acres")]
  days$date <- as.Date(days$date)

  list(from = "FPA FOD 7th edition, MTBS, ICS-209-PLUS and FIRED", fires = fires, large = large, shapes = shapes,
       reports = reports, days = days, study_area = outline(area, 300))
}

# ---- PRISM and gridMET ----

# Every day 1981-2025 at four long-running stations: the PRISM and gridMET cells they stand in, and what the station measured
build_prism_gridmet <- function(cfg = load_config()) {
  source(here::here("R/build_seasons.R"))
  years <- 1981:2025
  st <- do.call(rbind, lapply(cfg$daily_indices$stations, as.data.frame))
  st <- st[match(c("Phoenix Airport", "Tucson Airport", "Blythe Airport", "Organ Pipe Cactus"), st$name), ]; row.names(st) <- NULL
  vars <- list(prism = c("ppt", "tmax", "tmin", "tdmean", "vpdmax"), gridmet = c("pr", "tmmx", "vpd", "rmin", "vs", "erc"))
  path <- function(set, v, y) data_path(set, v, sprintf(if (set == "prism") "prism_%s_4km_daily_%d.nc" else "gridmet_%s_daily_%d.nc", v, y), cfg = cfg)
  # the whole study area as a fifth place, for rain only
  cells <- lapply(c(prism = "prism", gridmet = "gridmet"), function(set) {
    r <- terra::rast(path(set, vars[[set]][1], years[1]), lyrs = 1)
    area <- terra::vect(sf::st_transform(sf::st_sf(geometry = sf::st_union(study_area_sf("exploratory", cfg = cfg))), terra::crs(r, proj = TRUE)))
    list(at = terra::cellFromXY(r, as.matrix(st[c("lon", "lat")])), area = unique(terra::cells(r, area)[, "cell"]))
  })
  jobs <- do.call(rbind, lapply(names(vars), function(set) expand.grid(set = set, var = vars[[set]], year = years, stringsAsFactors = FALSE)))
  read <- function(i) {
    j <- jobs[i, ]; f <- path(j$set, j$var, j$year); r <- terra::rast(f); m <- read_daily_matrix(f, r); k <- cells[[j$set]]
    v <- m[k$at, , drop = FALSE]
    if (j$var %in% c("ppt", "pr")) v <- rbind(v, colMeans(m[k$area, , drop = FALSE], na.rm = TRUE))
    data.frame(place = rep(c(st$name, "Study area")[seq_len(nrow(v))], ncol(v)), date = rep(file_dates(r, j$year), each = nrow(v)), name = paste(j$set, j$var), value = as.vector(v))
  }
  out <- if (.Platform$OS.type == "windows") lapply(seq_len(nrow(jobs)), read) else parallel::mclapply(seq_len(nrow(jobs)), read, mc.cores = min(4, parallel::detectCores()))
  bad <- vapply(out, inherits, TRUE, "try-error")
  if (any(bad)) stop("could not read ", sum(bad), " files, for example: ", out[[which(bad)[1]]])
  out <- data.table::rbindlist(out)
  w <- data.table::dcast(out, place + date ~ name, value.var = "value")
  kelvin <- "gridmet tmmx"; w[[kelvin]] <- w[[kelvin]] - 273.15
  daily <- data.frame(place = w$place, date = w$date, prism_rain = w[["prism ppt"]], prism_tmax = w[["prism tmax"]], prism_tmin = w[["prism tmin"]],
                      prism_dewpoint = w[["prism tdmean"]], prism_vpdmax = w[["prism vpdmax"]], gridmet_rain = w[["gridmet pr"]], gridmet_tmax = w[[kelvin]],
                      gridmet_vpd = w[["gridmet vpd"]], gridmet_rhmin = w[["gridmet rmin"]], gridmet_wind = w[["gridmet vs"]], gridmet_erc = w[["gridmet erc"]])
  daily[-(1:2)] <- lapply(daily[-(1:2)], round, 2)
  daily$station_rain <- daily$station_tmax <- NA_real_
  for (i in seq_len(nrow(st))) {                                           # as measured, gaps left empty
    g <- utils::read.csv(data_path("ghcn_stations", paste0(st$id[i], ".csv"), cfg = cfg)); k <- which(daily$place == st$name[i])
    j <- match(format(daily$date[k]), g$DATE); daily$station_rain[k] <- g$PRCP[j]; daily$station_tmax[k] <- g$TMAX[j]
  }

  # Rain maps of one winter and one monsoon storm. A PRISM day is mostly the day before, so gridMET's map is of the day before.
  # Cells outside the study area are left out.
  storm <- function(day) {
    one <- function(set, v, d) {
      r <- terra::rast(path(set, v, as.integer(format(d, "%Y")))); m <- read_daily_matrix(path(set, v, as.integer(format(d, "%Y"))), r)[, which(file_dates(r, format(d, "%Y")) == d)]
      m[-cells[[set]]$area] <- NA
      list(lon = terra::xFromCol(r), lat = rev(terra::yFromRow(r)), rain = round(matrix(m, terra::ncol(r))[, rev(seq_len(terra::nrow(r)))], 1))
    }
    list(prism = one("prism", "ppt", day), gridmet = one("gridmet", "pr", day - 1))
  }
  days <- as.Date(c(winter = "2005-02-12", monsoon = "2021-08-29"))
  list(from = "PRISM daily 4 km, gridMET and NOAA GHCN-Daily stations", places = st[c("name", "lat", "lon")], daily = daily,
       storm_days = days, storms = lapply(days, storm), study_area = outline(study_area_sf("exploratory", cfg = cfg), 300))
}

# ---- Fuels: RAP and RPMS ----

build_fuels <- function(cfg = load_config()) {
  source(here::here("R/download_rpms.R"))
  ry <- 1986:2025; py <- 2016:2025
  area <- sf::st_sf(geometry = sf::st_union(study_area_sf("exploratory", cfg = cfg)))

  # Every 4 km cell of the study area, one row per cell and one column per year (lb/acre)
  f <- function(...) data_path(..., cfg = cfg)
  g <- rpms_prism_template(cfg)
  cell <- unique(terra::cells(g, terra::vect(sf::st_transform(area, terra::crs(g, proj = TRUE))))[, "cell"]); xy <- terra::xyFromCell(g, cell)
  at <- function(file, band) { r <- terra::rast(file); v <- terra::extract(r, xy); x <- v[[band]]; x[!(v$valid_frac >= 0.5)] <- NA; as.integer(round(x)) }
  by_year <- function(years, name, band) { m <- vapply(years, function(y) at(name(y), band), integer(nrow(xy))); colnames(m) <- years; m }
  rap <- function(y) f("rap_4km", sprintf("rap_production_4km_%d.tif", y))
  rpms <- function(p) function(y) f("rpms_4km", sprintf("rpms_ppa_4km_%d_%s.tif", y, p))
  farm <- f("geo_4km", "nlcd_exclude_240m.tif")
  share <- rep(NA_real_, nrow(xy))
  if (file.exists(farm)) { e <- terra::rast(farm); share <- round(terra::extract(terra::project(e, g, method = "average"), xy)[[1]], 2) } else warning("no farmland and town screen (", farm, ")", call. = FALSE)
  cells <- list(lon = round(xy[, 1], 4), lat = round(xy[, 2], 4), farm_town = share,
                rap_annual = by_year(ry, rap, "AFG"), rap_perennial = by_year(ry, rap, "PFG"), rpms = by_year(py, rpms("annual"), "ppa"),
                rpms_quarter = lapply(stats::setNames(paste0("Q", 1:4), paste0("Q", 1:4)), function(q) by_year(py, rpms(q), "ppa")))

  # Two places at the full 30 m, 3 km on a side. RPMS pixels are put on RAP's (nearest pixel), to compare them one to one
  spots <- data.frame(name = c("Cave Creek burn", "Goldwater burn"), lon = c(-112.088, -112.885), lat = c(34.006, 32.612))
  pixel <- function(i) {
    p <- sf::st_transform(sf::st_buffer(sf::st_transform(sf::st_as_sf(spots[i, ], coords = c("lon", "lat"), crs = 4326), 5070), 1500), 4326)
    win <- terra::ext(terra::vect(p)); cut <- function(file) terra::crop(terra::rast(file), win)
    one <- cut(f("rap", "production", sprintf("rap_production_v3_%d.tif", ry[1])))
    ints <- function(r, k) as.integer(terra::values(r[[k]]))
    rp <- lapply(ry, function(y) cut(f("rap", "production", sprintf("rap_production_v3_%d.tif", y))))
    rc <- lapply(ry, function(y) cut(f("rap", "cover", sprintf("rap_cover_v3_%d.tif", y))))
    wide <- function(l, k, years) { m <- vapply(l, ints, integer(terra::ncell(one)), k); colnames(m) <- years; m }
    ppa <- lapply(py, function(y) {
      r <- terra::rast(f("rpms", "ppa", sprintf("rpms_ppa_%d_annual.tif", y)))
      e <- terra::ext(terra::project(terra::vect(terra::ext(one), crs = "EPSG:4326"), terra::crs(r))) + 90
      terra::project(rpms_screen(terra::crop(r, e)), one[[1]], method = "near")
    })
    list(ncol = terra::ncol(one), nrow = terra::nrow(one), lon = round(terra::xFromCol(one), 5), lat = round(terra::yFromRow(one), 5),
         annual = wide(rp, "AFG", ry), perennial = wide(rp, "PFG", ry), rpms = wide(ppa, 1, py),
         cover = data.frame(year = ry, round(t(vapply(rc, function(r) unlist(terra::global(r, "mean", na.rm = TRUE)), numeric(6))), 1)))
  }
  pixels <- lapply(seq_len(nrow(spots)), pixel); names(pixels) <- spots$name
  for (n in spots$name) names(pixels[[n]]$cover)[-1] <- names(terra::rast(f("rap", "cover", sprintf("rap_cover_v3_%d.tif", ry[1]))))

  s <- utils::read.csv(f("rap", "production16day", "rap_production16day.csv"))
  s <- s[s$feature_id == "exploratory", c("date", "AFG", "PFG", "HER")]; s$date <- as.Date(s$date)
  names(s) <- c("date", "annual", "perennial", "all")
  list(from = "RAP v3 and RPMS", cells = cells, spots = spots, pixels = pixels, season = s[order(s$date), ], study_area = outline(area, 300))
}

# ---- ERA5 ----

# Hours around the Bush Fire (June 2020) and in a wet monsoon month (July 2021), with the values as stored in the files
build_era5 <- function(cfg = load_config()) {
  source(here::here("R/build_era5_summary.R"))
  places <- data.frame(name = c("Bush Fire", "Phoenix Airport"), lon = c(-111.462, -112.0036), lat = c(33.672, 33.4278))
  months <- as.Date(c("2020-06-01", "2021-07-01")); all_files <- era5_file_table()
  hourly <- list(); upper <- list(); project <- list()
  for (m in as.list(months)) {
    fl <- all_files[all_files$month %in% c(m, next_month(m)), ]
    k <- local_hours(m, cfg$era5_summary$utc_offset); t <- c(k$t, max(k$t) + 3600)       # one more, for the amounts of the last hour
    read <- function(product, names) {
      files <- fl[fl$product == product, ]; if (!nrow(files)) stop("No ", product, " files for ", m)
      g <- grib_open(files$path[1]); r <- grib_raster(g); at <- terra::cellFromXY(r, as.matrix(places[c("lon", "lat")]))
      grid <- list(raster = r, zones = list(`Study area` = at), grid = g$grid)
      for (i in seq_along(at)) grid$zones[[places$name[i]]] <- at[i]
      rd <- era5_reader(files, product, grid); on.exit(rd$close())
      v <- lapply(names, function(n) { grp <- Find(function(x) n %in% names(era5_param[[product]][[x]]), names(era5_param[[product]])); rd$get(grp, n, t)[at, , drop = FALSE] })
      x <- data.frame(place = rep(places$name, length(t)), time_utc = rep(as.POSIXct(t, origin = "1970-01-01", tz = "UTC"), each = length(at)), lapply(v, as.vector))
      names(x)[-(1:2)] <- names
      list(table = x[order(x$place, x$time_utc), ], grid = grid, files = files)
    }
    land <- read("land", c("t2m", "d2m", "u10", "v10", "skt", "sm1", "tp", "ssrd"))
    hourly <- c(hourly, list(land$table)); upper <- c(upper, list(read("regional_sl", c("cape", "blh", "fg10"))$table))
    d <- part_land(m, land$files, land$grid, cfg$era5_summary)$daily                    # the same places with the project's function
    project <- c(project, list(d[d$region %in% places$name, c("date", "region", "tmax", "tmin", "rhmin", "vpdmax", "wind", "windmax", "ppt", "sun")]))
  }
  bind <- function(l) { x <- do.call(rbind, l); row.names(x) <- NULL; x }
  a <- read_era5_set("land"); if (is.null(a)) stop("No ERA5 summaries: run Rscript R/run_era5_summary.R")
  a <- a$daily[a$daily$region == "Study area", c("date", "tmax", "tmin", "rhmin", "vpdmax", "wind", "windmax", "sm1", "sm2", "ppt")]
  ics <- utils::read.csv(data_path("ics209_fires", "ics209_reports.csv", cfg = cfg)); ics <- ics[grepl("^2020_.*_BUSH$", ics$incident_id), ]
  hours <- data_path("wind_check", "hours.csv", cfg = cfg)
  list(from = "ERA5-Land and ERA5 (Copernicus Climate Change Service), ICS-209-PLUS and our wind check", places = places, hourly = bind(hourly), upper = bind(upper),
       project = bind(project), area = a, bush = ics[c("report_time", "acres", "growth_ac")],
       wind_hours = if (file.exists(hours)) utils::read.csv(hours) else NULL)
}

# ---- Run ----

builders <- list(fire_records = build_fire_records, prism_gridmet = build_prism_gridmet, fuels = build_fuels, era5 = build_era5)

save_walkthrough_data <- function(names = names(builders)) {
  unknown <- setdiff(names, names(builders))
  if (length(unknown)) stop("no walkthrough data called ", paste(unknown, collapse = ", "), ". There are: ", paste(names(builders), collapse = ", "))
  for (n in names) {
    d <- c(list(made = format(Sys.Date())), builders[[n]]())
    f <- data_path("walkthroughs", paste0(n, ".rds"))
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    saveRDS(d, f, version = 3)
    rows <- vapply(Filter(is.data.frame, d), nrow, 1L)
    cat(sprintf("%s: %.1f MB (%s)\n", f, file.size(f) / 1e6, paste(rows, names(rows), collapse = ", ")))
  }
}

if (sys.nframe() == 0) {
  args <- commandArgs(TRUE)
  save_walkthrough_data(if (length(args)) args else names(builders))
}
