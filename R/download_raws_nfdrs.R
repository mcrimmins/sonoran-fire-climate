# Download NFDRS outputs (ERC, BI, IC, SC, KBDI, GSI, dead and live fuel moistures) for RAWS
# stations from the FEMS read-only GraphQL API (nfdrsObs), for the fuel models in
# config.yml (raws: nfdrs_fuel_models), one compressed CSV per station per year:
#   <raw_dir>/raws/nfdrs/<station_id>/raws_nfdrs_<station_id>_<year>.csv.gz
# Companion to R/download_raws_hourly.R (weather): same station list (raw/raws/stations.csv),
# credentials (FEMS_USER, FEMS_KEY in ~/.Renviron), log (raw/raws/download_log.txt, lines
# labelled "NFDRS"), ntfy alerts and resume behaviour.
#
# Fuel models (NFDRS 2016): V grass, W grass-shrub, X brush, Y timber, Z slash. Default V and Y:
# V for desert grass fuels, Y to match the NFDRSChartBuilder app and agency practice.
# All fuel models for a station-year go in one file (fuel_model column). Changing the list in
# config.yml does not refetch finished years; delete raw/raws/nfdrs (or use overwrite = TRUE).
#
# What is saved: values as served, no QC. FEMS computes NFDRS hourly (nfdr_type O = observed;
# F = forecast rows, if any, are kept and labelled). Times: observation_time (UTC),
# observation_time_lst and display_hour_lst (station local). Years here are station-local
# years (the query uses LocalStationTime, as tested in NFDRSChartBuilder), unlike the weather
# files, which are split by UTC year.
#
# Usage:
#   source("R/download_raws_nfdrs.R")
#   get_raws_nfdrs_station_year("21202", 2024)
#   get_raws_nfdrs_range()
# Headless: Rscript R/run_raws_download.R nfdrs ...  (see that file)

source(here::here("R/download_raws_hourly.R"))

# nfdrsObs fields. Confirmed set returned data in NFDRSChartBuilder (2026-08); the others are
# in the FEMS guide and kept if the server accepts them.
.nfdrs_fields_confirmed <- c("station_id", "observation_time", "observation_time_lst",
                             "display_hour_lst", "nfdr_type", "fuel_model", "kbdi",
                             "one_hr_tl_fuel_moisture", "ten_hr_tl_fuel_moisture",
                             "hun_hr_tl_fuel_moisture", "thou_hr_tl_fuel_moisture",
                             "ignition_component", "spread_component",
                             "energy_release_component", "burning_index",
                             "herbaceous_lfi_fuel_moisture", "woody_lfi_fuel_moisture", "gsi")
.nfdrs_fields <- c(.nfdrs_fields_confirmed, "display_hour", "fuel_model_version", "quality_code")

.nfdrs_query <- function(fields) paste0('
  query NfdrsObs($fuelModels: String!, $stationIds: String,
                 $startDateRange: Date, $endDateRange: Date,
                 $hasHistoricData: TriState, $dateTimeFormat: DateTimeFormat,
                 $sortBy: NfdrObsSortBy, $sortOrder: SortOrder, $page: Int, $perPage: Int) {
    nfdrsObs(fuelModels: $fuelModels, stationIds: $stationIds,
             startDateRange: $startDateRange, endDateRange: $endDateRange,
             hasHistoricData: $hasHistoricData, dateTimeFormat: $dateTimeFormat,
             sortBy: $sortBy, sortOrder: $sortOrder, page: $page, per_page: $perPage) {
      _metadata { page per_page total_count page_count }
      data { ', paste(fields, collapse = " "), ' }
    }
  }')

get_raws_nfdrs_station_year <- function(station_id, year, overwrite = FALSE,
                                        refresh_current = TRUE) {
  cfg <- load_config()
  station_id <- as.character(station_id)
  fuel_models <- unlist(cfg$raws$nfdrs_fuel_models) %||% c("V", "Y")
  out_dir <- raw_path("raws", "nfdrs", station_id)
  out_file <- file.path(out_dir, sprintf("raws_nfdrs_%s_%d.csv.gz", station_id, year))
  is_current <- year >= as.integer(format(Sys.Date(), "%Y"))
  if (file.exists(out_file) && !overwrite && !(is_current && refresh_current)) {
    message("exists, skipping: ", basename(out_file)); return(invisible(out_file))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()

  parts <- list()
  for (fm in fuel_models) {
    fields <- if (isTRUE(.raws_state$nfdrs_confirmed_only)) .nfdrs_fields_confirmed else .nfdrs_fields
    vars <- list(fuelModels = fm, stationIds = station_id,
                 startDateRange = sprintf("%d-01-01", year),
                 endDateRange = sprintf("%d-12-31", year),
                 hasHistoricData = "ALL", dateTimeFormat = "LocalStationTime",
                 sortBy = "observation_time", sortOrder = "asc")
    d <- fems_query_fields(.nfdrs_query, fields, .nfdrs_fields_confirmed, vars, "nfdrsObs", cfg)
    if (nrow(d) > 0) {
      if (!all(.nfdrs_fields %in% names(d))) .raws_state$nfdrs_confirmed_only <- TRUE
      parts[[fm]] <- d
    }
    Sys.sleep(cfg$raws$pause_seconds)
  }

  if (length(parts) == 0) {
    fields <- if (isTRUE(.raws_state$nfdrs_confirmed_only)) .nfdrs_fields_confirmed else .nfdrs_fields
    out <- as.data.frame(setNames(replicate(length(fields), character(0), simplify = FALSE), fields))
  } else {
    cols <- Reduce(intersect, lapply(parts, names))
    out <- do.call(rbind, lapply(parts, function(p) p[, cols, drop = FALSE]))
    rownames(out) <- NULL
    out <- out[!duplicated(out[, c("observation_time", "nfdr_type", "fuel_model")]), , drop = FALSE]
  }

  part <- paste0(out_file, ".part")
  con <- gzfile(part, "w")
  utils::write.csv(out, con, row.names = FALSE, na = "")
  close(con)
  file.rename(part, out_file)

  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  if (nrow(out) == 0) {
    raws_log(sprintf("  NFDRS %s %d: no data (empty file saved) in %d s", station_id, year, secs))
  } else {
    n_fm <- table(out$fuel_model)
    raws_log(sprintf("  NFDRS %s %d: %d rows (%s) in %d s", station_id, year, nrow(out),
                     paste(names(n_fm), n_fm, sep = " ", collapse = ", "), secs))
  }
  invisible(out_file)
}

# NFDRS for all stations (or station_ids), each over its own period of record unless
# years is given. Returns the failed station-years.
get_raws_nfdrs_range <- function(station_ids = NULL, years = NULL, refresh_current = TRUE,
                                 refresh_stations = FALSE) {
  raws_loop(function(id, yr, rc) get_raws_nfdrs_station_year(id, yr, refresh_current = rc),
            "NFDRS", station_ids, years, refresh_current, refresh_stations)
}
