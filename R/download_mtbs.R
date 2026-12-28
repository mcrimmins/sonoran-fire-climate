# MTBS (Monitoring Trends in Burn Severity): burned area boundaries (fire perimeters) and
# fire occurrence points, 1984 to the latest completed MTBS year, for large fires
# (reported > 1000 ac in the West, > 500 ac in the East).
#
# Two steps:
#   1. get_mtbs()        downloads the national bulk shapefiles and clips them to the download
#                        box (config.yml bbox), into datasets: mtbs (raw):
#        mtbs_perimeter_data.zip, mtbs_fod_pts_data.zip    (originals, untouched)
#        mtbs_perimeters_studybox.gpkg                      (burned area polygons in the box)
#        mtbs_points_studybox.gpkg                          (one point per fire in the box)
#   2. build_mtbs_fires() writes one tidy row per MTBS fire, linked to FPA FOD, into
#      datasets: mtbs_fires (processed):
#        mtbs_fires.gpkg   perimeters + tidy columns (layer "mtbs_fires")
#        mtbs_fires.csv    the same without geometry
#        mtbs_fod_link.csv one row per FPA FOD record that names an MTBS fire (MTBS_ID)
#
# Tidy columns (mtbs_fires): event_id, fire_name, incid_type, ig_date, year, fire_year,
#   month, acres (MTBS burned area boundary acres), map_prog, asmnt_type, irwin_id,
#   lon, lat (MTBS point), in_exploratory, in_official_4000, in_official_3000 (polygon
#   intersects the boundary; NA when that boundary file is not on the machine),
#   acres_in_exploratory, acres_in_official_4000, acres_in_official_3000 (the part of acres inside each
#   boundary), edge_group (desert, crossing or edge: crossing_group() in R/setup.R; NA for fires that don't touch
#   the exploratory polygon),
#   and from FPA FOD (NA when no FOD record names this fire):
#   n_fod, fod_ids, fod_cause (Human, Natural, Mixed, Missing/undetermined),
#   fod_discovery_date (earliest), fod_cont_date (latest containment date),
#   fod_duration_days, fod_size_ac (sum of linked records).
#
# Link to FPA FOD: FOD's MTBS_ID field holds the MTBS Event_ID (e.g. AZ3264011215920200606).
# Several FOD records can point to one MTBS fire (complexes, merged fires). FOD covers
# 1992-2024, so 1984-1991 MTBS fires have no FOD link by design.
#
# Source: MTBS Project (USDA Forest Service / U.S. Geological Survey). https://www.mtbs.gov
#   Bulk downloads: https://burnseverity.cr.usgs.gov/direct-download (product MTBS).
#   URLs are in config.yml (mtbs:). If they fail, download the two zips by hand from that page
#   and put them in the datasets: mtbs folder; the script then skips the download.
#
# Not downloaded: burn severity rasters (dNBR, thematic severity classes). Optional if ever
# needed: annual CONUS thematic burn severity mosaics or per-fire bundles from the same
# Direct Download page. The perimeter attributes already carry the dNBR class thresholds.
#
# Usage (on nimbus; the cloud sandbox can't reach the USGS host):
#   source("R/download_mtbs.R")
#   get_mtbs()            # download + clip (skips zips newer than mtbs: refresh_days)
#   build_mtbs_fires()    # tidy table + FOD link (needs fpa_fod_studybox.gpkg for the link)

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})

# Download one zip unless a recent copy is there. Returns the zip path.
mtbs_fetch_zip <- function(url, out_dir, refresh_days = 180, overwrite = FALSE) {
  zip <- file.path(out_dir, basename(url))
  age <- if (file.exists(zip)) as.numeric(difftime(Sys.time(), file.mtime(zip), units = "days")) else Inf
  if (!overwrite && age <= refresh_days) {
    message("Have ", basename(zip), " (", round(age), " days old)")
    return(zip)
  }
  message("Downloading ", basename(url), " ...")
  old <- options(timeout = max(3600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  tmp <- paste0(zip, ".part")
  ok <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
                 error = function(e) { message("  failed: ", conditionMessage(e)); FALSE })
  if (!ok || !file.exists(tmp) || file.size(tmp) < 1e5) {
    unlink(tmp)
    if (file.exists(zip)) {
      warning("Download of ", basename(url), " failed; keeping the existing copy", call. = FALSE)
      return(zip)
    }
    stop("Could not download ", url, ". Download it by hand from ",
         "https://burnseverity.cr.usgs.gov/direct-download (product MTBS) into ", out_dir)
  }
  file.rename(tmp, zip)
  message("  ", round(file.size(zip) / 2^20), " MB")
  zip
}

# Read the shapefile inside a zip, keeping only features that intersect the download box.
# The box filter runs inside GDAL (wkt_filter), so the national file is never fully loaded.
mtbs_read_clipped <- function(zip, box_4326) {
  shp <- grep("\\.shp$", utils::unzip(zip, list = TRUE)$Name, value = TRUE, ignore.case = TRUE)
  if (length(shp) == 0) stop("No .shp in ", basename(zip))
  dsn <- paste0("/vsizip/", normalizePath(zip, winslash = "/"), "/", shp[1])
  crs <- sf::st_crs(sf::st_layers(dsn)$crs[[1]])
  box <- sf::st_transform(box_4326, crs)
  x <- sf::st_read(dsn, wkt_filter = sf::st_as_text(box), quiet = TRUE)
  # wkt_filter can use bounding boxes only; keep exact intersections (planar, layer CRS)
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
  x <- x[lengths(suppressMessages(sf::st_intersects(x, box))) > 0, ]
  attr(x, "source_layer") <- shp[1]
  x
}

get_mtbs <- function(overwrite = FALSE) {
  cfg <- load_config()
  m <- cfg$mtbs
  out_dir <- data_path("mtbs", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  b <- cfg$bbox
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, xmax = b$xmax, ymin = b$ymin, ymax = b$ymax),
                                   crs = 4326))
  refresh <- m$refresh_days %||% 180

  out <- list()
  for (what in c("perimeters", "points")) {
    url <- m[[paste0(what, "_url")]]
    zip <- mtbs_fetch_zip(url, out_dir, refresh, overwrite)
    gpkg <- file.path(out_dir, paste0("mtbs_", what, "_studybox.gpkg"))
    if (!file.exists(gpkg) || overwrite || file.mtime(zip) > file.mtime(gpkg)) {
      x <- mtbs_read_clipped(zip, box)
      message(what, ": ", nrow(x), " fires in the download box (", attr(x, "source_layer"), ")")
      message("  fields: ", paste(names(x), collapse = ", "))
      sf::st_write(x, gpkg, layer = paste0("mtbs_", what), delete_dsn = TRUE, quiet = TRUE)
    }
    out[[what]] <- gpkg
  }

  perims <- sf::st_read(out$perimeters, quiet = TRUE)
  yrs <- range(as.integer(format(as.Date(mtbs_col(perims, "Ig_Date")), "%Y")), na.rm = TRUE)
  write_data_readme(
    out_dir,
    dataset = "MTBS burned area boundaries and fire occurrence points",
    source_url = "https://www.mtbs.gov ; bulk files: https://burnseverity.cr.usgs.gov/direct-download (product MTBS)",
    version = paste0("National composite shapefiles as downloaded (zip dates ",
                     paste(format(file.mtime(file.path(out_dir, basename(c(m$perimeters_url, m$points_url)))),
                                  "%Y-%m-%d"), collapse = ", "),
                     "); ignition years in the box ", yrs[1], "-", yrs[2]),
    call = "R/download_mtbs.R :: get_mtbs()",
    notes = paste0(
      "mtbs_perimeters_studybox.gpkg / mtbs_points_studybox.gpkg = fires intersecting the box ",
      paste(unlist(cfg$bbox), collapse = ", "), " (whole polygons, not cut at the box edge).\n",
      "Limitations: only fires reported > 1000 ac (West) are mapped, plus some smaller ones mapped ",
      "for other programs (see Map_Prog); boundaries are from Landsat pre/post scenes, so unburned ",
      "islands are included and dates are the reported ignition date; the most recent year is ",
      "often incomplete; acres are the MTBS mapped boundary, not the incident report.\n",
      "Tidy per-fire table with FPA FOD link: build_mtbs_fires() -> datasets: mtbs_fires (processed)."))
  invisible(out)
}

# First matching column (case-insensitive) of an sf/data.frame, or NA vector.
mtbs_col <- function(x, ...) {
  nm <- names(x)
  hit <- nm[match(tolower(c(...)), tolower(nm))]
  hit <- hit[!is.na(hit)][1]
  if (is.na(hit)) return(rep(NA, nrow(x)))
  v <- x[[hit]]
  if (inherits(v, "sfc")) rep(NA, nrow(x)) else v
}

# Collapse FOD cause classes of the records linked to one fire.
fod_cause_class <- function(x) {
  x <- as.character(x)
  cls <- ifelse(grepl("natural|lightning", x, TRUE), "Natural",
                ifelse(grepl("human", x, TRUE), "Human", NA))
  u <- unique(cls[!is.na(cls)])
  if (length(u) == 0) "Missing/undetermined" else if (length(u) == 1) u else "Mixed"
}

# Add the acres inside each boundary and edge_group. The mapped share inside is applied to the MTBS acres.
add_mtbs_inside <- function(fires, cfg = load_config()) {
  fp <- sf::st_make_valid(sf::st_transform(sf::st_geometry(fires), 5070))
  m2 <- function(g) as.numeric(sf::st_area(g))
  share <- function(boundary, cutoff = NULL) {
    a <- tryCatch(study_area_sf(boundary, cutoff, fallback = FALSE, cfg = cfg), error = function(e) NULL)
    if (is.null(a)) return(rep(NA_real_, length(fp)))
    a <- sf::st_union(a)
    out <- numeric(length(fp))
    for (i in which(lengths(sf::st_intersects(fp, a)) > 0)) out[i] <- min(1, sum(m2(sf::st_intersection(fp[i], a))) / m2(fp[i]))
    out
  }
  s <- share("exploratory")
  fires$acres_in_exploratory <- fires$acres * s
  fires$acres_in_official_4000 <- fires$acres * share("official", 4000)
  fires$acres_in_official_3000 <- fires$acres * share("official", 3000)
  fires$edge_group <- ifelse(s > 0, as.character(crossing_group(s)), NA)
  fires
}

# Tables made before 2026-12-25 lack the acres inside each boundary; one made without the study area file has them empty
mtbs_lacks_inside <- function(fires) is.null(fires$acres_in_exploratory) || all(is.na(fires$acres_in_exploratory))

# The processed table as sf, with the acres inside each boundary worked out if it lacks them. Use this in analyses
# instead of reading the file, so they don't depend on when the table was made.
read_mtbs_fires <- function(cfg = load_config()) {
  fires <- sf::st_read(data_path("mtbs_fires", "mtbs_fires.gpkg", cfg = cfg), quiet = TRUE)
  fires$ig_date <- as.Date(fires$ig_date)
  if (mtbs_lacks_inside(fires)) fires <- add_mtbs_inside(fires, cfg)
  if (mtbs_lacks_inside(fires)) stop("Acres inside the study area can't be worked out: is ", study_area_file("exploratory", cfg = cfg), " there?")
  fires
}

# Start date of each fire: the MTBS ignition date, or the linked FPA FOD discovery date where the two are more than
# date_gap_days apart (MTBS dates the King Valley Fire of October 2005 to January 1).
mtbs_start_date <- function(fires, gap_days = load_config()$crossing_fires$date_gap_days) {
  d <- as.Date(fires$ig_date)
  if (is.null(fires$fod_discovery_date)) return(d)
  fod <- as.Date(fires$fod_discovery_date)
  swap <- (abs(as.numeric(fod - d)) > gap_days) %in% TRUE
  d[swap] <- fod[swap]
  d
}

# write = FALSE returns the table without writing it (used by the catalog page when the
# processed files are not there yet).
build_mtbs_fires <- function(fod_file = data_path("fpa_fod", "fpa_fod_studybox.gpkg"), write = TRUE) {
  cfg <- load_config()
  pfile <- data_path("mtbs", "mtbs_perimeters_studybox.gpkg", cfg = cfg)
  qfile <- data_path("mtbs", "mtbs_points_studybox.gpkg", cfg = cfg)
  if (!file.exists(pfile)) stop("Run get_mtbs() first (", basename(pfile), " not found)")
  p <- sf::st_read(pfile, quiet = TRUE)

  ig <- as.Date(mtbs_col(p, "Ig_Date"))
  fires <- p |>
    transmute(event_id = toupper(trimws(as.character(mtbs_col(p, "Event_ID")))),
              fire_name = as.character(mtbs_col(p, "Incid_Name")),
              incid_type = as.character(mtbs_col(p, "Incid_Type")),
              ig_date = ig,
              year = as.integer(format(ig, "%Y")),
              fire_year = as.integer(fire_year(ig)),
              month = as.integer(format(ig, "%m")),
              acres = as.numeric(mtbs_col(p, "BurnBndAc")),
              map_prog = as.character(mtbs_col(p, "Map_Prog")),
              asmnt_type = as.character(mtbs_col(p, "Asmnt_Type")),
              irwin_id = as.character(mtbs_col(p, "irwinID")),
              lon = as.numeric(mtbs_col(p, "BurnBndLon")),
              lat = as.numeric(mtbs_col(p, "BurnBndLat")))
  # Fill coordinates from the occurrence points where the perimeter lacks them
  if (file.exists(qfile) && anyNA(fires$lon)) {
    q <- sf::st_read(qfile, quiet = TRUE)
    qx <- sf::st_coordinates(sf::st_transform(q, 4326))
    qid <- toupper(trimws(as.character(mtbs_col(q, "Event_ID"))))
    i <- match(fires$event_id, qid)
    fires$lon <- dplyr::coalesce(fires$lon, qx[i, 1])
    fires$lat <- dplyr::coalesce(fires$lat, qx[i, 2])
  }
  dups <- sum(duplicated(fires$event_id))
  if (dups) message(dups, " duplicated Event_IDs (multiple polygons for one fire); kept as separate rows")

  # Boundary flags (NA when that boundary file is missing on this machine)
  fp <- sf::st_make_valid(sf::st_transform(fires, 5070))
  flag <- function(boundary, cutoff = NULL) {
    a <- tryCatch(study_area_sf(boundary, cutoff, fallback = FALSE, cfg = cfg), error = function(e) NULL)
    if (is.null(a)) return(rep(NA, nrow(fp)))
    lengths(sf::st_intersects(fp, sf::st_union(a))) > 0
  }
  fires$in_exploratory <- flag("exploratory")
  fires$in_official_4000 <- flag("official", 4000)
  fires$in_official_3000 <- flag("official", 3000)
  fires <- add_mtbs_inside(fires, cfg)

  # FPA FOD link via MTBS_ID
  link <- NULL
  if (file.exists(fod_file)) {
    fod <- sf::st_drop_geometry(sf::st_read(fod_file, quiet = TRUE))
    mid <- toupper(trimws(as.character(mtbs_col(fod, "MTBS_ID"))))
    has <- !is.na(mid) & nzchar(mid)
    link <- data.frame(
      fod_id = mtbs_col(fod, "FOD_ID")[has],
      fpa_id = as.character(mtbs_col(fod, "FPA_ID"))[has],
      mtbs_id = mid[has],
      mtbs_fire_name = as.character(mtbs_col(fod, "MTBS_FIRE_NAME"))[has],
      fod_fire_name = as.character(mtbs_col(fod, "FIRE_NAME"))[has],
      discovery_date = as.Date(mtbs_col(fod, "DISCOVERY_DATE"))[has],
      cont_date = as.Date(mtbs_col(fod, "CONT_DATE"))[has],
      fire_size_ac = as.numeric(mtbs_col(fod, "FIRE_SIZE"))[has],
      cause_class = as.character(mtbs_col(fod, "NWCG_CAUSE_CLASSIFICATION"))[has],
      general_cause = as.character(mtbs_col(fod, "NWCG_GENERAL_CAUSE"))[has],
      stringsAsFactors = FALSE)
    link$in_mtbs_box <- link$mtbs_id %in% fires$event_id
    by_fire <- link |>
      group_by(mtbs_id) |>
      summarise(n_fod = n(),
                fod_ids = paste(fod_id, collapse = ";"),
                fod_cause = fod_cause_class(cause_class),
                fod_discovery_date = suppressWarnings(min(discovery_date, na.rm = TRUE)),
                fod_cont_date = suppressWarnings(max(cont_date, na.rm = TRUE)),
                fod_size_ac = sum(fire_size_ac, na.rm = TRUE), .groups = "drop") |>
      mutate(fod_discovery_date = if_else(is.finite(fod_discovery_date), fod_discovery_date, as.Date(NA)),
             fod_cont_date = if_else(is.finite(fod_cont_date), fod_cont_date, as.Date(NA)),
             fod_duration_days = as.integer(fod_cont_date - fod_discovery_date))
    fires <- left_join(fires, by_fire, by = c("event_id" = "mtbs_id"))
    fod_years <- range(as.integer(mtbs_col(fod, "FIRE_YEAR")), na.rm = TRUE)
    n_fod_era <- sum(fires$year >= fod_years[1] & fires$year <= fod_years[2], na.rm = TRUE)
    message(sum(!is.na(fires$n_fod)), " of ", n_fod_era, " MTBS fires in the FOD period have a FOD record; ",
            sum(!link$in_mtbs_box), " FOD records name an MTBS fire not in the box clip")
  } else {
    message("No FPA FOD file (", basename(fod_file), "); skipping the FOD link. ",
            "Run source('R/download_fpa_fod.R'); get_fpa_fod() and then build_mtbs_fires() again.")
  }

  fires <- arrange(fires, ig_date, event_id)
  attr(fires, "fod_link") <- link
  if (!write) return(fires)
  out_dir <- data_path("mtbs_fires", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sf::st_write(fires, file.path(out_dir, "mtbs_fires.gpkg"), layer = "mtbs_fires",
               delete_dsn = TRUE, quiet = TRUE)
  utils::write.csv(sf::st_drop_geometry(fires), file.path(out_dir, "mtbs_fires.csv"), row.names = FALSE)
  if (!is.null(link)) utils::write.csv(link, file.path(out_dir, "mtbs_fod_link.csv"), row.names = FALSE)
  message("Wrote ", nrow(fires), " fires to ", out_dir)
  invisible(fires)
}
