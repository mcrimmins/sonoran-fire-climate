# ICS-209-PLUS (release 2, 1999-2020): incident status reports (form ICS-209) filed during larger
# wildfires, usually daily: size, containment, crews, aircraft, cost, structures threatened.
# This is how a fire grew and what was sent to it, for the fire event summaries.
#
# Two steps:
#   1. get_ics209()    downloads three zips from figshare, unchanged, into datasets: ics209 (raw):
#        ics209plus-reference.zip   field definitions
#        ics209plus-wildfire.zip    cleaned incidents and reports (whole country)
#        ics209plus-source.zip      original government tables (427 MB), used to recount crews
#   2. build_ics209()  writes the study-box tables to datasets: ics209_fires (processed):
#        ics209_fires.csv / .gpkg   one row per incident
#        ics209_reports.csv         one row per status report
#        ics209_fod_link.csv        one row per incident and FPA FOD record (FOD_ID, MTBS_ID)
#
# Source: St. Denis et al. (2023) Scientific Data 10:112, https://doi.org/10.1038/s41597-023-01955-0
#   Data: https://doi.org/10.6084/m9.figshare.19858927
#
# What build_ics209() changes, and why (published values are kept beside the changed ones):
# - Crews and aircraft, 2014 on. The published totals average each resource type over the agencies
#   that sent it instead of adding the agencies up, so they are too low (Bighorn Fire 2020: peak 380
#   published, 1,196 in the original table). Totals here are sums from the original table.
#   Reports up to 2013 use another form and are kept as published (2011 checked: 99.5% match).
# - Zero personnel means the resources section was left empty, so it becomes NA. Aircraft are NA
#   only when that section is empty; otherwise 0 means none.
# - Locations. 1999-2001 fires often have the latitude repeated as the longitude. Those, missing
#   locations, and locations more than 50 km from the linked FPA FOD fire use the FOD location
#   (coord_source = "fod").
# - Growth is recomputed as the increase over the largest size reported so far. A size more than
#   twice, or less than half, both neighbouring reports is flagged (acres_suspect) and skipped.
# - Percent contained is NA where the number is acres of a management area (unit MMA) or over 100.
#
# Times are local times as entered on the form. Reports are snapshots: growth belongs to the time
# since the previous report, not to the calendar date of the report.
#
# Usage (minutes; about 520 MB of downloads):
#   source("R/download_ics209.R")
#   get_ics209()
#   build_ics209()

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(sf)
  library(data.table)
})
for (p in c("jsonlite", "readxl")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the '", p, "' package first")
}

get_ics209 <- function(overwrite = FALSE) {
  cfg <- load_config()
  out_dir <- data_path("ics209", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  op <- options(timeout = max(3600, getOption("timeout"))); on.exit(options(op), add = TRUE)
  api <- sprintf("https://api.figshare.com/v2/articles/%s/versions/%s", cfg$ics209$figshare_id, cfg$ics209$version)
  art <- jsonlite::fromJSON(api)
  files <- art$files[match(cfg$ics209$files, art$files$name), ]
  if (anyNA(files$name)) stop("not in the figshare release: ", paste(setdiff(cfg$ics209$files, art$files$name), collapse = ", "))
  for (i in seq_len(nrow(files))) {
    dest <- file.path(out_dir, files$name[i])
    ok <- function(f) file.exists(f) && identical(unname(tools::md5sum(f)), files$computed_md5[i])
    if (!overwrite && ok(dest)) { message("Have ", basename(dest)); next }
    message("Downloading ", basename(dest), " (", round(files$size[i] / 1e6), " MB)")
    part <- paste0(dest, ".part")
    utils::download.file(files$download_url[i], part, mode = "wb", quiet = TRUE, method = "libcurl")
    if (!ok(part)) { unlink(part); stop(basename(dest), ": checksum does not match figshare; run again") }
    if (!file.rename(part, dest)) stop("could not write ", dest)
  }
  write_data_readme(
    out_dir,
    dataset = "ICS-209-PLUS incident status reports, 1999-2020 (release 2)",
    source_url = paste0("https://doi.org/", art$doi),
    version = paste0("figshare version ", art$version, ", published ", substr(art$published_date, 1, 10)),
    call = "R/download_ics209.R :: get_ics209()",
    notes = paste0(
      "Zips as served (whole country). Study-box tables: build_ics209() -> datasets: ics209_fires (processed).\n",
      "Limitations: only fires that needed an ICS-209 (roughly 100+ acres in timber, 300+ in grass or brush); ",
      "reporting was not mandatory before 2006; values are estimates at report time; crew and aircraft ",
      "totals from 2014 on are too low as published (see the script header)."))
  invisible(out_dir)
}

# Read one CSV or Excel table from inside a zip. `file` is matched at the end of the path.
ics209_read <- function(zip, file, ...) {
  members <- utils::unzip(zip, list = TRUE)$Name
  m <- members[endsWith(members, file) & !grepl("__MACOSX", members, fixed = TRUE)]
  if (length(m) != 1) stop(length(m), " files match ", file, " in ", basename(zip))
  ex <- tempfile("ics209_"); on.exit(unlink(ex, recursive = TRUE))
  utils::unzip(zip, files = m, exdir = ex, junkpaths = TRUE)
  if (grepl("\\.xlsx$", m)) return(as.data.table(readxl::read_excel(file.path(ex, basename(m)), guess_max = 1e5)))
  data.table::fread(file.path(ex, basename(m)), na.strings = c("", "NA", "nan"), showProgress = FALSE, ...)
}

# Personnel and aircraft per report from the original resources table, 2014-2020. The 2020 file is
# cumulative (it holds every report since 2014). Resource type ids change each year, so names come
# from the lookup tables of all years.
ics209_resources <- function(zip) {
  excel <- function(year, table) sprintf("excel/%d/%s", year, table)
  u <- ics209_read(zip, excel(2020, "SIT209_HISTORY_INCIDENT_209_RES_UTILIZATIONS.csv"))
  look <- rbindlist(lapply(2014:2020, function(y) {
    table <- switch(as.character(y), `2014` = "SIT209_HISTORY_SIT209_LOOKUP_CODES.xlsx", `2016` = "SIT209_LOOKUP_CODES.csv",
                    "SIT209_HISTORY_SIT209_LOOKUP_CODES.csv")
    x <- ics209_read(zip, excel(y, table))
    x[CODE_TYPE == "RESOURCE_TYPE", .(id = as.numeric(LUCODES_IDENTIFIER), type = CODE_NAME)]
  }))
  u[, type := look$type[match(as.numeric(RESTYP_IDENTIFIER), look$id)]]
  unnamed <- u[is.na(type) & RESOURCE_QUANTITY > 0, .N]
  if (unnamed > 0) warning(unnamed, " resource rows have an unknown type and are not counted as aircraft", call. = FALSE)
  air <- paste0("Helicopter|Airtanker|Fixed Wing|Air Attack|Reconnaissance Aircraft|Lead Plane|",
                "^VLAT$|^ASM$|^Type 3 (Multi|Single).engine|^Heavy \\(Type|^Medium \\(Type")
  u[, .(personnel = sum(as.numeric(RESOURCE_PERSONNEL), na.rm = TRUE),
        aircraft = sum(as.numeric(RESOURCE_QUANTITY)[grepl(air, type)], na.rm = TRUE)),
    by = .(report_id = as.numeric(INC209R_IDENTIFIER))]
}

# Location of each incident: the form's point of origin, or the linked FOD fire's (see header)
ics209_locate <- function(x, max_km = 50) {
  km <- 111.2 * sqrt((x$POO_LATITUDE - x$LRGST_FOD_LATITUDE)^2 +
                       ((x$POO_LONGITUDE - x$LRGST_FOD_LONGITUDE) * cos(x$LRGST_FOD_LATITUDE * pi / 180))^2)
  mirrored <- abs(x$POO_LONGITUDE + x$POO_LATITUDE) < 1e-6
  bad <- is.na(x$POO_LATITUDE) | is.na(x$POO_LONGITUDE) | mirrored %in% TRUE | (km > max_km) %in% TRUE
  fod <- bad & !is.na(x$LRGST_FOD_LATITUDE)
  data.table(lon = fifelse(fod, x$LRGST_FOD_LONGITUDE, fifelse(bad, NA_real_, x$POO_LONGITUDE)),
             lat = fifelse(fod, x$LRGST_FOD_LATITUDE, fifelse(bad, NA_real_, x$POO_LATITUDE)),
             coord_source = fifelse(fod, "fod", fifelse(bad, NA_character_, "report")),
             report_to_fod_km = fifelse(mirrored %in% TRUE, NA_real_, round(km, 1)))
}

# FOD_FIRE_LIST text -> one row per FOD record:
# [{'ID': 216377, 'MTBS_ID': 'AZ31...(NAME)', 'COORDS': (31.7, -110.6), 'CAUSE': ..., 'SIZE': 965.0, ...}]
ics209_fod_link <- function(id, txt) {
  keep <- !is.na(txt); id <- id[keep]; txt <- txt[keep]
  recs <- strsplit(txt, "(?<=\\}), (?=\\{)", perl = TRUE)
  r <- unlist(recs)
  get <- function(re) { m <- regmatches(r, regexec(re, r, perl = TRUE)); vapply(m, function(v) if (length(v) == 2) v[2] else NA_character_, "") }
  out <- data.table(incident_id = rep(id, lengths(recs)), fod_id = as.numeric(get("'ID': ([0-9]+)")),
                    mtbs_id = get("'MTBS_ID': ['\"]([^'\"(]+)"), fod_cause = get("'CAUSE': ['\"]([^'\"]+)"),
                    fod_size_ac = as.numeric(get("'SIZE': ([0-9.eE+-]+)")))
  if (anyNA(out$fod_id)) stop(sum(is.na(out$fod_id)), " FOD records could not be read from FOD_FIRE_LIST")
  out
}

# Growth between reports of one incident (rows in time order). start = discovery time.
ics209_growth <- function(acres, time, start) {
  n <- length(acres)
  prev <- shift(acres); nxt <- shift(acres, -1)
  suspect <- (acres > 2 * prev & acres > 2 * nxt) | (acres < prev / 2 & acres < nxt / 2)
  suspect <- suspect %in% TRUE
  growth <- days <- rep(NA_real_, n)
  top <- 0; last <- start
  for (i in which(!suspect & !is.na(acres))) {
    growth[i] <- max(0, acres[i] - top)
    days[i] <- as.numeric(difftime(time[i], last, units = "days"))
    top <- max(top, acres[i]); last <- time[i]
  }
  # Under a day apart (or a discovery date after the first report): count as one day
  list(suspect, growth, days, growth / pmax(days, 1, na.rm = TRUE))
}

ics209_time <- function(x) {
  x <- as.character(x)
  as.POSIXct(ifelse(nchar(x) == 10, paste(x, "00:00:00"), x), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")  # local clock time
}

build_ics209 <- function() {
  cfg <- load_config()
  z <- function(part) data_path("ics209", paste0("ics209plus-", part, ".zip"), cfg = cfg)
  if (!all(file.exists(z(c("wildfire", "source"))))) stop("Run get_ics209() first")
  b <- cfg$bbox

  message("Reading incidents")
  inc <- ics209_read(z("wildfire"), "ics209-plus-wf_incidents_1999to2020.csv")
  inc <- cbind(inc, ics209_locate(inc))
  no_loc <- inc[is.na(lon) & POO_STATE %in% c("AZ", "CA")]
  message("  ", nrow(no_loc), " AZ / CA incidents have no usable location and are left out")
  inc <- inc[lon >= b$xmin & lon <= b$xmax & lat >= b$ymin & lat <= b$ymax]
  message("  ", nrow(inc), " incidents in the download box")

  message("Reading status reports")
  rep <- ics209_read(z("wildfire"), "ics209-plus-wf_sitreps_1999to2020.csv", select = c(
    "INCIDENT_ID", "INC209R_IDENTIFIER", "CY", "REPORT_FROM_DATE", "REPORT_TO_DATE", "STATUS", "ACRES",
    "PCT_CONTAINED_COMPLETED", "PCT_CONT_COMPL_UOM_ABBREV", "TOTAL_PERSONNEL", "TOTAL_AERIAL",
    "EST_IM_COST_TO_DATE", "STR_THREATENED", "STR_DESTROYED", "GROWTH_POTENTIAL", "GEN_FIRE_BEHAVIOR",
    "FUEL_MODEL", "LOCAL_TIMEZONE", "WEATHER_CONCERNS_NARR"))
  rep <- rep[INCIDENT_ID %in% inc$INCIDENT_ID]
  message("Recounting crews and aircraft from the original table")
  res <- ics209_resources(z("source"))
  k <- match(as.numeric(rep$INC209R_IDENTIFIER), res$report_id)
  new <- rep$CY >= 2014
  pct_ok <- !(rep$PCT_CONT_COMPL_UOM_ABBREV %in% "MMA") & rep$PCT_CONTAINED_COMPLETED <= 100
  reports <- rep[, .(
    incident_id = INCIDENT_ID, report_time = ics209_time(REPORT_TO_DATE), report_from = ics209_time(REPORT_FROM_DATE),
    time_zone = LOCAL_TIMEZONE, status = STATUS, acres = as.numeric(ACRES),
    pct_contained = fifelse(pct_ok, as.numeric(PCT_CONTAINED_COMPLETED), NA_real_),
    personnel = fifelse(new, res$personnel[k], as.numeric(TOTAL_PERSONNEL)),
    aircraft = fifelse(new, res$aircraft[k], as.numeric(TOTAL_AERIAL)),
    personnel_published = as.numeric(TOTAL_PERSONNEL), aircraft_published = as.numeric(TOTAL_AERIAL),
    cost_to_date = as.numeric(EST_IM_COST_TO_DATE), structures_threatened = as.numeric(STR_THREATENED),
    structures_destroyed = as.numeric(STR_DESTROYED), growth_potential = GROWTH_POTENTIAL,
    fire_behavior = GEN_FIRE_BEHAVIOR, fuel_model = FUEL_MODEL, weather_text = WEATHER_CONCERNS_NARR)]
  if (anyNA(reports$report_time)) stop(sum(is.na(reports$report_time)), " report times could not be read")
  reports[personnel %in% 0, personnel := NA]
  reports[is.na(personnel) & aircraft %in% 0, aircraft := NA]
  # Same incident and time entered twice: keep the one with the most personnel (the last, if equal)
  reports[, row := .I]
  setorder(reports, incident_id, report_time, personnel, row, na.last = FALSE)
  n0 <- nrow(reports)
  reports <- reports[!duplicated(reports, by = c("incident_id", "report_time"), fromLast = TRUE)]
  message("  ", nrow(reports), " reports (", n0 - nrow(reports), " repeats of the same report time dropped)")
  reports[, row := NULL]

  inc[, discovery_time := ics209_time(DISCOVERY_DATE)]
  reports[, start := inc$discovery_time[match(incident_id, inc$INCIDENT_ID)]]
  reports[, c("acres_suspect", "growth_ac", "days_since_last", "growth_ac_day") :=
            ics209_growth(acres, report_time, start[1]), by = incident_id]
  reports[, start := NULL]

  link <- ics209_fod_link(inc$INCIDENT_ID, inc$FOD_FIRE_LIST)
  pick <- function(x, w) if (all(is.na(w))) x[NA_integer_] else x[which.max(w)]
  top <- function(w) if (all(is.na(w))) NA_real_ else max(w, na.rm = TRUE)
  sums <- reports[, .(first_report = min(report_time), last_report = max(report_time), n_reports = .N,
                      max_growth_ac_day = top(growth_ac_day), max_growth_time = pick(report_time, growth_ac_day),
                      peak_personnel = top(personnel), peak_personnel_time = pick(report_time, personnel),
                      peak_aircraft = top(aircraft), peak_personnel_published = top(personnel_published)), by = incident_id]
  ids <- link[, .(n_fod = .N, fod_ids = paste(fod_id, collapse = ";"), fod_size_ac = sum(fod_size_ac),
                  mtbs_ids = paste(unique(mtbs_id[!is.na(mtbs_id)]), collapse = ";")), by = incident_id]
  ids[mtbs_ids == "", mtbs_ids := NA]
  causes <- c(H = "Human", L = "Lightning", U = "Unknown", O = "Other")
  fires <- inc[, .(incident_id = INCIDENT_ID, incident_number = INCIDENT_NUMBER, fire_name = INCIDENT_NAME,
                   type = INCTYP_ABBREVIATION, complex = as.logical(COMPLEX), cause = unname(causes[CAUSE]),
                   state = POO_STATE, year = as.integer(START_YEAR), discovery_time,
                   final_acres = as.numeric(FINAL_ACRES), projected_cost = as.numeric(PROJECTED_FINAL_IM_COST),
                   structures_destroyed = as.numeric(STR_DESTROYED_TOTAL), lon, lat, coord_source, report_to_fod_km)]
  # base:: because R/setup.R attaches the config package, whose own merge() hides base R's
  fires <- base::merge(fires, sums, by = "incident_id", all.x = TRUE)
  fires <- base::merge(fires, ids, by = "incident_id", all.x = TRUE)
  fires[is.na(n_fod), n_fod := 0L]
  setorder(fires, discovery_time, incident_id)

  pts <- sf::st_as_sf(fires, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  flag <- function(boundary, cutoff = NULL) {
    a <- tryCatch(study_area_sf(boundary, cutoff, fallback = FALSE, cfg = cfg), error = function(e) NULL)
    if (is.null(a)) return(rep(NA, nrow(pts)))
    lengths(sf::st_intersects(sf::st_transform(pts, 5070), sf::st_union(a))) > 0
  }
  pts$in_exploratory <- flag("exploratory")
  pts$in_official_4000 <- flag("official", 4000)
  pts$in_official_3000 <- flag("official", 3000)

  out_dir <- data_path("ics209_fires", cfg = cfg)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # Times are written as local clock time, without a zone
  csv <- function(x, f) fwrite(x, file.path(out_dir, f), dateTimeAs = "write.csv")
  csv(as.data.table(sf::st_drop_geometry(pts)), "ics209_fires.csv")
  csv(reports, "ics209_reports.csv")
  csv(link, "ics209_fod_link.csv")
  sf::st_write(pts, file.path(out_dir, "ics209_fires.gpkg"), layer = "ics209_fires", delete_dsn = TRUE, quiet = TRUE)
  message("Wrote ", nrow(pts), " incidents and ", nrow(reports), " reports to ", out_dir)
  invisible(pts)
}
