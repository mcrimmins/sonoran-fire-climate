# Download ERA5 and ERA5-Land from the Copernicus Climate Data Store (CDS), one request per
# product group per month, server-side subset to each product's box:
#   <raw_dir>/era5/<product>/<year>/era5_<product>_<group>_<YYYY>-<MM>.nc
#   <raw_dir>/era5/download_log.txt
# Products, areas, hours and variables are set in config.yml (era5: products). Defaults:
#   land         ERA5-Land hourly, 0.1 deg, study box: T, dewpoint, wind, pressure, skin T,
#                soil moisture layers 1-4 (group "instant"); precip, solar, evaporation,
#                potential evaporation (group "accum")
#   synoptic_pl  ERA5 pressure levels 250/500/700/850 hPa, 0.25 deg, 6-hourly, wide domain
#   synoptic_sl  ERA5 single levels (MSLP, precipitable water, moisture flux), same domain/times
#   regional_sl  ERA5 single levels hourly around the study area: CAPE, CIN, PBL height,
#                K and Total Totals indices, PW, gusts, convective and total precip
#
# Access: R package ecmwfr (>= 2.0) and a CDS account. This repo is PUBLIC, so the token goes
# only in ~/.Renviron on each machine, never in a project file:
#   ecmwfr_PAT=<your CDS personal access token>   (CDS website > your profile > API token)
# and accept the licences once on the CDS website (profile > Licences, or the dataset's
# download tab): "Licence to use Copernicus Products" covers ERA5 and ERA5-Land.
#
# Gotchas, kept here so analyses get them right:
# - Times are UTC (valid_time). ERA5 accumulations (group accum, regional_sl) cover the hour
#   ending at valid_time. ERA5-LAND accumulations are running totals since 00 UTC: the hourly
#   amount is the difference between consecutive hours, and the 00 UTC value is the previous
#   day's total. Accumulated variables are in metres (precip, evaporation) and J/m2 (radiation).
# - Recent months are ERA5T (preliminary); refresh_months re-downloads them on each run.
# - CDS may return a zip when a request mixes variable types (e.g. instant and accumulated);
#   variables are grouped to avoid that, but if a zip arrives its files are unpacked and saved as
#   era5_<product>_<group>_<YYYY>-<MM>_<part>.nc.
#
# Resumable: finished months are skipped. Files are copied in as *.part and renamed when complete.
#
# Usage:
#   source("R/download_era5.R")
#   get_era5_month("land", "instant", 2024, 6)       # one request (test)
#   get_era5_range("land", years = 1979:2025)
# Headless: Rscript R/run_era5_download.R  (see that file)

source(here::here("R/setup.R"))

era5_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- raw_path("era5", "download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

era5_check_key <- function() {
  if (!requireNamespace("ecmwfr", quietly = TRUE)) stop("Install the 'ecmwfr' package first")
  if (utils::packageVersion("ecmwfr") < "2.0.0") stop("ecmwfr >= 2.0.0 is needed for the current CDS")
  if (nzchar(Sys.getenv("ecmwfr_PAT"))) return(invisible(TRUE))
  ok <- tryCatch(nzchar(ecmwfr::wf_get_key()), error = function(e) FALSE)
  if (!ok) stop("No CDS token. Add ecmwfr_PAT=<token> to ~/.Renviron and restart R ",
                "(see the header of R/download_era5.R).", call. = FALSE)
  invisible(TRUE)
}

# Newest month to request: lag_months before the current month
era5_last_month <- function(cfg = load_config()) {
  d <- seq(as.Date(format(Sys.Date(), "%Y-%m-01")), by = "-1 month", length.out = cfg$era5$lag_months + 1)
  d[length(d)]
}

era5_hours <- function(pc) {
  h <- unlist(pc$hours)
  if (identical(h, "all")) sprintf("%02d:00", 0:23) else h
}

era5_stem <- function(product, group, year, month) sprintf("era5_%s_%s_%d-%02d", product, group, year, month)

# Number of time steps in a NetCDF from CDS (dimension valid_time, or time in older files)
era5_n_times <- function(path) {
  nc <- ncdf4::nc_open(path); on.exit(ncdf4::nc_close(nc))
  d <- intersect(c("valid_time", "time"), names(nc$dim))
  if (length(d) == 0) return(NA_integer_)
  nc$dim[[d[1]]]$len
}

get_era5_month <- function(product, group, year, month, overwrite = FALSE) {
  cfg <- load_config(); ec <- cfg$era5
  pc <- ec$products[[product]]
  if (is.null(pc)) stop("Unknown ERA5 product in config.yml: ", product)
  vars <- unlist(pc$groups[[group]])
  if (length(vars) == 0) stop("Unknown group '", group, "' for product ", product)
  out_dir <- raw_path("era5", product, year)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- era5_stem(product, group, year, month)
  pat <- paste0("^", stem, "(_.+)?\\.nc$")
  have <- list.files(out_dir, pattern = pat, full.names = TRUE)
  m0 <- as.Date(sprintf("%d-%02d-01", year, month))
  recent <- m0 > seq(era5_last_month(cfg), by = "-1 month", length.out = ec$refresh_months + 1)[ec$refresh_months + 1]
  if (length(have) > 0 && !overwrite && !recent) {
    message("exists, skipping: ", stem); return(invisible(have))
  }
  days <- format(seq(m0, seq(m0, by = "1 month", length.out = 2)[2] - 1, by = "day"), "%d")
  hours <- era5_hours(pc)
  expected <- length(days) * length(hours)

  request <- list(
    dataset_short_name = pc$dataset,
    variable = vars,
    year = as.character(year),
    month = sprintf("%02d", month),
    day = days,
    time = hours,
    data_format = "netcdf",
    download_format = "unarchived",
    area = unlist(pc$area),
    target = paste0(stem, ".download"))
  if (!is.null(pc$product_type)) request$product_type <- unlist(pc$product_type)
  if (!is.null(pc$pressure_level)) request$pressure_level <- unlist(pc$pressure_level)
  if (!is.null(pc$grid)) request$grid <- unlist(pc$grid)

  tmp_dir <- file.path(tempdir(), stem)
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  t0 <- Sys.time()
  f <- NULL
  for (attempt in seq_len(ec$retries)) {
    res <- tryCatch(ecmwfr::wf_request(request, path = tmp_dir, time_out = ec$time_out_hours * 3600,
                                       retry = 60, verbose = FALSE),
                    error = function(e) e)
    if (is.character(res) && file.exists(res) && file.size(res) > 1000) { f <- res; break }
    err <- if (inherits(res, "error")) conditionMessage(res) else
      "CDS queue did not finish in time_out_hours (request left in the CDS queue was deleted)"
    if (!inherits(res, "error") && !is.character(res)) try(res$delete(), silent = TRUE)
    era5_log("    ", stem, " attempt ", attempt, " failed: ", substr(gsub("\\s+", " ", err), 1, 300))
    if (grepl("licen[cs]e|401|403|authenti|not authorized|Unauthorized", err, ignore.case = TRUE)) {
      stop("CDS refused the request (token or licence): ", err, call. = FALSE)
    }
    if (grepl("too large|cost limit", err, ignore.case = TRUE)) {
      stop("CDS says the request is too large; split the group's variables in config.yml: ", err, call. = FALSE)
    }
    if (attempt < ec$retries) Sys.sleep(120 * attempt)
  }
  if (is.null(f)) stop("ERA5 ", stem, ": all attempts failed")

  # Zip (mixed variable types) or a single NetCDF?
  magic <- readBin(f, "raw", 2)
  if (identical(magic, charToRaw("PK"))) {
    unz <- file.path(tmp_dir, "unzipped"); dir.create(unz)
    utils::unzip(f, exdir = unz)
    parts <- list.files(unz, pattern = "\\.nc$", full.names = TRUE, recursive = TRUE)
    if (length(parts) == 0) stop("ERA5 ", stem, ": zip held no NetCDF files")
    names(parts) <- if (length(parts) == 1) paste0(stem, ".nc") else
      paste0(stem, "_", gsub("[^A-Za-z0-9]+", "-", tools::file_path_sans_ext(basename(parts))), ".nc")
  } else {
    parts <- stats::setNames(f, paste0(stem, ".nc"))
  }

  # Check time steps, then copy in (*.part, renamed when complete) and replace older files
  short <- character(0)
  for (i in seq_along(parts)) {
    n <- tryCatch(era5_n_times(parts[i]), error = function(e) stop("ERA5 ", stem, ": unreadable NetCDF: ", conditionMessage(e)))
    if (!is.na(n) && n < expected) short <- c(short, sprintf("%s has %d of %d steps", names(parts)[i], n, expected))
  }
  unlink(have)
  for (i in seq_along(parts)) {
    dest <- file.path(out_dir, names(parts)[i])
    part <- paste0(dest, ".part")
    if (!file.copy(parts[i], part, overwrite = TRUE)) stop("could not write ", part)
    file.rename(part, dest)
  }
  mb <- round(sum(file.size(parts)) / 1e6, 1)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  era5_log(sprintf("  %s: %d file(s), %s MB, %s min%s", stem, length(parts), mb, mins,
                   if (recent) " (recent month, ERA5T)" else ""))
  if (length(short) > 0) {
    era5_log("    WARNING: ", paste(short, collapse = "; "))
    notify(paste(short, collapse = "; "), title = "ERA5 download: missing time steps",
           priority = "high", tags = "warning")
  }
  invisible(file.path(out_dir, names(parts)))
}

get_era5_range <- function(product, years = NULL, groups = NULL) {
  cfg <- load_config(); ec <- cfg$era5
  pc <- ec$products[[product]]
  if (is.null(pc)) stop("Unknown ERA5 product in config.yml: ", product)
  last <- era5_last_month(cfg)
  if (is.null(years)) years <- ec$start_year:as.integer(format(last, "%Y"))
  if (is.null(groups)) groups <- names(pc$groups)
  for (yr in years) {
    for (mo in 1:12) {
      if (as.Date(sprintf("%d-%02d-01", yr, mo)) > last) break
      for (g in groups) get_era5_month(product, g, yr, mo)
    }
  }
  write_data_readme(
    raw_path("era5", product),
    dataset = paste0("ERA5 / ERA5-Land from the Copernicus CDS: product '", product, "' (", pc$dataset, ")"),
    source_url = paste0("https://cds.climate.copernicus.eu/datasets/", pc$dataset),
    version = "As served by CDS on the download date; recent months are ERA5T (preliminary)",
    call = "R/download_era5.R :: get_era5_range()",
    notes = paste0(
      "Area (N, W, S, E): ", paste(unlist(pc$area), collapse = ", "), "\n",
      "Hours (UTC): ", paste(era5_hours(pc), collapse = " "), "\n",
      if (!is.null(pc$pressure_level)) paste0("Pressure levels (hPa): ", paste(unlist(pc$pressure_level), collapse = ", "), "\n") else "",
      paste(sprintf("Group %s: %s", names(pc$groups),
                    vapply(pc$groups, function(v) paste(unlist(v), collapse = ", "), "")), collapse = "\n"), "\n",
      "One NetCDF per group per month, regular lon/lat grid as served (ERA5 0.25 deg, ERA5-Land 0.1 deg).\n",
      "ERA5-Land accumulations are running totals since 00 UTC; ERA5 accumulations cover the hour ending at valid_time.\n",
      "Progress log: ../download_log.txt.\n",
      "Limitations: coarse grid misses terrain detail; ERA5/ERA5-Land precipitation is weak in the desert, so use it ",
      "for patterns and timing, not local amounts; ERA5-Land soil moisture is a model product (no assimilation)."))
}
