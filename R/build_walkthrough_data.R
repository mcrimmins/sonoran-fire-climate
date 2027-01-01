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

# ---- Run ----

builders <- list(fire_records = build_fire_records)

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
