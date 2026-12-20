# Download ERA5 and ERA5-Land from the Copernicus Climate Data Store (CDS), one request per
# product group per month, server-side subset to each product's box:
#   <era5 dir>/<product>/<year>/era5_<product>_<group>_<YYYY>-<MM>.nc (or .grib, see data_format)
#   <era5 dir>/download_log.txt
# <era5 dir> is config era5: out_dir if set (e.g. an external drive), else <raw_dir>/era5.
# Products, areas, hours and variables are set in config.yml (era5: products). Defaults:
#   land         ERA5-Land hourly, 0.1 deg, study box: T, dewpoint, wind, pressure, skin T,
#                soil moisture layers 1-4 (group "instant"); precip, solar, evaporation,
#                potential evaporation (group "accum")
#   synoptic_pl  ERA5 pressure levels 500/700/850 hPa (z, T, q, u, v), 0.25 deg, 6-hourly, wide domain
#   synoptic_sl  ERA5 single levels (MSLP, precipitable water, moisture flux, CAPE), same domain/times
#   synoptic_jet ERA5 250 hPa height and wind, same domain/times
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
# - CDS has an unpublished per-request cost limit (lower for NetCDF than GRIB). If a month is
#   too large, the script splits it by variables, then by days, and saves the pieces as
#   era5_<product>_<group>_<YYYY>-<MM>_pNN.<ext>; download_log.txt lists what each piece holds.
#   A month counts as done only when all its pieces are in place (they are copied in together).
#
# Resumable: finished months are skipped. Files are copied in as *.part and renamed when complete.
#
# Usage:
#   source("R/download_era5.R")
#   get_era5_month("land", "instant", 2024, 6)       # one request (test)
#   get_era5_range("land", years = 1979:2025)
# Headless: Rscript R/run_era5_download.R  (see that file)

source(here::here("R/setup.R"))

# ERA5 folder: config datasets: era5: dir, else era5: out_dir (e.g. an external drive),
# else <raw_dir>/era5 (see data_path() in R/setup.R)
era5_path <- function(...) data_path("era5", ...)

era5_log <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(...))
  message(line)
  log_file <- era5_path("download_log.txt")
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

# Free space (GB) on the disk holding dir, from df; NA if unknown (e.g. Windows without df)
era5_free_gb <- function(dir) {
  out <- tryCatch(suppressWarnings(system2("df", c("-Pk", shQuote(dir)), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  if (length(out) < 2) return(NA_real_)
  as.numeric(strsplit(trimws(out[length(out)]), "\\s+")[[1]][4]) / 1e6
}

# Errors that should stop the whole run (credentials, licence, request size, full disk);
# anything else fails just that month, which a rerun retries.
era5_fatal <- function(msg) {
  structure(class = c("era5_fatal", "error", "condition"), list(message = msg, call = NULL))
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
# Time steps in a GRIB file: layers / (variables x levels). GRIB keeps ERA5's native 16-bit
# packing, about half the size of float32 NetCDF; terra reads it (and Python's cfgrib/xarray).
era5_grib_n_times <- function(path, n_fields) {
  as.integer(era5_grib_n_messages(path) / n_fields)
}

# Count GRIB messages by walking the file's message headers (GRIB1 and GRIB2 both). CDS files
# can mix editions: ERA5 K index and Total Totals come as GRIB2 inside an otherwise GRIB1 file,
# and terra/GDAL skips them ("different geometry"), so counting terra layers undercounts.
era5_grib_n_messages <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  size <- file.size(path); pos <- 0; n <- 0L
  num <- function(b) sum(as.numeric(b) * 256^((length(b) - 1):0))
  while (pos + 16 <= size) {
    seek(con, pos)
    h <- readBin(con, "raw", 16)
    if (!identical(rawToChar(h[1:4]), "GRIB")) {
      # tolerate padding between messages: scan ahead for the next "GRIB"
      seek(con, pos)
      buf <- readBin(con, "raw", min(65536, size - pos))
      hit <- grepRaw("GRIB", buf, fixed = TRUE)
      if (length(hit) == 0) break
      pos <- pos + hit - 1; next
    }
    ed <- as.integer(h[8])
    len <- if (ed == 2) num(h[9:16]) else if (ed == 1) num(h[5:7]) else NA
    if (is.na(len) || len <= 0) stop("unreadable GRIB header at byte ", pos)
    n <- n + 1L; pos <- pos + len
  }
  n
}

era5_n_times <- function(path) {
  nc <- ncdf4::nc_open(path); on.exit(ncdf4::nc_close(nc))
  d <- intersect(c("valid_time", "time"), names(nc$dim))
  if (length(d) == 0) return(NA_integer_)
  nc$dim[[d[1]]]$len
}

# Split sizes that CDS accepted, per "product group", for the rest of this R session
.era5_split <- new.env()

era5_too_large <- function(msg) {
  structure(class = c("era5_too_large", "error", "condition"), list(message = msg, call = NULL))
}

# One CDS request (retries for transient errors). Returns a named character vector of local
# files: names are the final file names (pstem + extension; zips are unpacked into several).
era5_fetch <- function(pc, vars, year, month, days, fmt, pstem, tmp_dir, ec) {
  ext <- if (fmt == "grib") ".grib" else ".nc"
  request <- list(
    dataset_short_name = pc$dataset,
    variable = vars,
    year = as.character(year),
    month = sprintf("%02d", month),
    day = days,
    time = era5_hours(pc),
    data_format = fmt,
    download_format = "unarchived",
    area = unlist(pc$area),
    target = paste0(pstem, ".download"))
  if (!is.null(pc$product_type)) request$product_type <- unlist(pc$product_type)
  if (!is.null(pc$pressure_level)) request$pressure_level <- unlist(pc$pressure_level)
  if (!is.null(pc$grid)) request$grid <- unlist(pc$grid)
  f <- NULL
  for (attempt in seq_len(ec$retries)) {
    res <- tryCatch(ecmwfr::wf_request(request, path = tmp_dir, time_out = ec$time_out_hours * 3600,
                                       retry = 60, verbose = FALSE),
                    error = function(e) e)
    if (is.character(res) && file.exists(res) && file.size(res) > 1000) { f <- res; break }
    err <- if (inherits(res, "error")) conditionMessage(res) else
      "CDS queue did not finish in time_out_hours (request left in the CDS queue was deleted)"
    if (!inherits(res, "error") && !is.character(res)) try(res$delete(), silent = TRUE)
    err <- substr(gsub("\\s+", " ", err), 1, 300)
    # Size first: CDS sends "too large" with HTTP 403 and "permission denied" in the same message
    if (grepl("too large|cost limit", err, ignore.case = TRUE)) stop(era5_too_large(err))
    era5_log("    ", pstem, " attempt ", attempt, " failed: ", err)
    if (grepl("licen[cs]e|401|403|authenti|not authorized|Unauthorized|permission denied", err, ignore.case = TRUE)) {
      stop(era5_fatal(paste0("CDS refused the request (token or licence): ", err)))
    }
    if (attempt < ec$retries) Sys.sleep(120 * attempt)
  }
  if (is.null(f)) stop("ERA5 ", pstem, ": all attempts failed")
  # Zip (mixed variable types) or a single file?
  if (identical(readBin(f, "raw", 2), charToRaw("PK"))) {
    unz <- file.path(tmp_dir, paste0(pstem, "_unzipped")); dir.create(unz)
    utils::unzip(f, exdir = unz)
    unlink(f)
    parts <- list.files(unz, pattern = "\\.(nc|grib|grb)$", full.names = TRUE, recursive = TRUE)
    if (length(parts) == 0) stop("ERA5 ", pstem, ": zip held no data files")
    names(parts) <- if (length(parts) == 1) paste0(pstem, ext) else
      paste0(pstem, "_", gsub("[^A-Za-z0-9]+", "-", tools::file_path_sans_ext(basename(parts))), ext)
    return(parts)
  }
  stats::setNames(f, paste0(pstem, ext))
}

get_era5_month <- function(product, group, year, month, overwrite = FALSE) {
  cfg <- load_config(); ec <- cfg$era5
  pc <- ec$products[[product]]
  if (is.null(pc)) stop("Unknown ERA5 product in config.yml: ", product)
  vars <- unlist(pc$groups[[group]])
  if (length(vars) == 0) stop("Unknown group '", group, "' for product ", product)
  out_dir <- era5_path(product, year)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- era5_stem(product, group, year, month)
  fmt <- pc$data_format %||% "netcdf"
  ext <- if (fmt == "grib") ".grib" else ".nc"
  pat <- paste0("^", stem, "(_.+)?\\.(nc|grib)$")
  have <- list.files(out_dir, pattern = pat, full.names = TRUE)
  m0 <- as.Date(sprintf("%d-%02d-01", year, month))
  recent <- m0 > seq(era5_last_month(cfg), by = "-1 month", length.out = ec$refresh_months + 1)[ec$refresh_months + 1]
  if (length(have) > 0 && !overwrite && !recent) {
    message("exists, skipping: ", stem); return(invisible(structure(have, skipped = TRUE)))
  }
  free <- era5_free_gb(out_dir)
  min_free <- ec$min_free_gb %||% 20
  if (!is.na(free) && free < min_free) {
    stop(era5_fatal(sprintf("only %.0f GB free on the ERA5 disk (min_free_gb %s); stopping. Free space or set era5: out_dir",
                            free, min_free)))
  }
  days <- format(seq(m0, seq(m0, by = "1 month", length.out = 2)[2] - 1, by = "day"), "%d")
  hours <- era5_hours(pc)

  tmp_dir <- file.path(tempdir(), stem)
  dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  t0 <- Sys.time()

  # CDS rejects requests over its cost limit ("cost limits exceeded" / "request is too large");
  # the limit is lower for NetCDF than GRIB and not published. So: try the whole month; if CDS
  # says too large, halve the variables per request, then the days per request, and retry.
  # The split that worked is remembered for the rest of the run for this product/group.
  key <- paste(product, group)
  sp <- .era5_split[[key]] %||% list(nv = length(vars), nd = 31L)   # 31 = whole month
  repeat {
    v_chunks <- split(vars, ceiling(seq_along(vars) / sp$nv))
    d_chunks <- split(days, ceiling(seq_along(days) / sp$nd))
    pieces <- expand.grid(v = seq_along(v_chunks), d = seq_along(d_chunks))
    one <- nrow(pieces) == 1
    parts <- character(0); piece_vars <- list(); piece_days <- list()
    unlink(list.files(tmp_dir, full.names = TRUE), recursive = TRUE)
    too_large <- NULL
    for (k in seq_len(nrow(pieces))) {
      pv <- v_chunks[[pieces$v[k]]]; pd <- d_chunks[[pieces$d[k]]]
      pstem <- if (one) stem else sprintf("%s_p%02d", stem, k)
      got <- tryCatch(era5_fetch(pc, pv, year, month, pd, fmt, pstem, tmp_dir, ec),
                      era5_too_large = function(e) e)
      if (inherits(got, "era5_too_large")) { too_large <- got; break }
      for (nm in names(got)) {
        parts[nm] <- got[[nm]]; piece_vars[[nm]] <- pv; piece_days[[nm]] <- pd
      }
    }
    if (is.null(too_large)) break
    if (sp$nv > 1) sp$nv <- ceiling(sp$nv / 2) else if (sp$nd > 1) sp$nd <- ceiling(min(sp$nd, length(days)) / 2) else
      stop(era5_fatal(paste0("CDS says even one variable for one day is too large: ", conditionMessage(too_large))))
    .era5_split[[key]] <- sp
    era5_log(sprintf("    %s too large for CDS; retrying as %d variable(s) x %d day(s) per request",
                     stem, sp$nv, sp$nd))
  }
  if (length(parts) > 1) {
    era5_log(sprintf("    %s: %d pieces: %s", stem, length(parts), paste(sprintf("%s = %s, days %s-%s",
      sub(paste0("^", stem, "_?"), "", tools::file_path_sans_ext(names(parts))),
      vapply(piece_vars, paste, "", collapse = "+"),
      vapply(piece_days, `[`, "", 1), vapply(piece_days, function(d) d[length(d)], "")), collapse = "; ")))
  }

  # Check time steps, then copy in (*.part, renamed when complete) and replace older files
  short <- character(0)
  for (i in seq_along(parts)) {
    nm <- names(parts)[i]
    nf <- length(piece_vars[[nm]]) * max(1, length(unlist(pc$pressure_level)))
    exp_i <- length(piece_days[[nm]]) * length(hours)
    n <- tryCatch(if (fmt == "grib") era5_grib_n_times(parts[i], nf) else era5_n_times(parts[i]),
                  error = function(e) stop("ERA5 ", stem, ": unreadable file: ", conditionMessage(e)))
    if (!is.na(n) && n < exp_i) short <- c(short, sprintf("%s has %d of %d steps", nm, n, exp_i))
  }
  unlink(have)
  # Two steps so a month is never half there: copy every piece as *.part, then rename them all
  dests <- file.path(out_dir, names(parts))
  for (i in seq_along(parts)) {
    if (!file.copy(parts[i], paste0(dests[i], ".part"), overwrite = TRUE)) stop("could not write ", dests[i], ".part")
  }
  for (d in dests) file.rename(paste0(d, ".part"), d)
  mb <- round(sum(file.size(parts)) / 1e6, 1)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  era5_log(sprintf("  %s: %d file(s), %s MB, %s min%s", stem, length(parts), mb, mins,
                   if (recent) " (recent month, ERA5T)" else ""))
  if (length(short) > 0) {
    era5_log("    WARNING: ", paste(short, collapse = "; "))
    notify(paste(short, collapse = "; "), title = "ERA5 download: missing time steps",
           priority = "high", tags = "warning", important = FALSE)   # counts toward max_per_run
  }
  invisible(file.path(out_dir, names(parts)))
}

get_era5_range <- function(product, years = NULL, groups = NULL, max_consecutive_failures = 5) {
  cfg <- load_config(); ec <- cfg$era5
  pc <- ec$products[[product]]
  if (is.null(pc)) stop("Unknown ERA5 product in config.yml: ", product)
  last <- era5_last_month(cfg)
  if (is.null(years)) years <- ec$start_year:as.integer(format(last, "%Y"))
  if (is.null(groups)) groups <- names(pc$groups)
  failed <- character(0); n_row <- 0
  # Daily summary (config notify: era5_summary_hours, default 24): months fetched since the last
  # summary, the latest month, failures. Sent as important so a weeks-long run isn't cut off by
  # max_per_run; one per stream per day stays far under ntfy's ~250/day.
  every_h <- cfg$notify$era5_summary_hours %||% 24
  last_sum <- Sys.time(); n_new <- 0; n_fail_new <- 0; latest <- NA_character_
  for (yr in years) {
    for (mo in 1:12) {
      if (as.Date(sprintf("%d-%02d-01", yr, mo)) > last) break
      for (g in groups) {
        ok <- tryCatch({ r <- get_era5_month(product, g, yr, mo); structure(TRUE, fetched = !isTRUE(attr(r, "skipped"))) }, error = function(e) {
          if (inherits(e, "era5_fatal")) stop(e)
          era5_log("  FAILED ", era5_stem(product, g, yr, mo), ": ", conditionMessage(e))
          FALSE
        })
        if (!ok) { failed <- c(failed, era5_stem(product, g, yr, mo)); n_row <- n_row + 1; n_fail_new <- n_fail_new + 1 }
        else { n_row <- 0; if (isTRUE(attr(ok, "fetched"))) { n_new <- n_new + 1; latest <- sprintf("%s %d-%02d", g, yr, mo) } }
        if (every_h > 0 && as.numeric(difftime(Sys.time(), last_sum, units = "hours")) >= every_h) {
          notify(sprintf("%s %d-%d on %s: %d requests done in the last %s h (latest %s); %d failed%s",
                         product, years[1], years[length(years)], Sys.info()[["nodename"]], n_new, every_h,
                         if (is.na(latest)) "none" else latest, n_fail_new,
                         if (length(failed) > 0) sprintf(" (%d this run, rerun retries)", length(failed)) else ""),
                 title = "ERA5 download: daily summary", priority = "low", tags = "bar_chart", important = TRUE)
          last_sum <- Sys.time(); n_new <- 0; n_fail_new <- 0
        }
        if (ok) next
        if (length(failed) == 1) {
          notify(sprintf("%s: first failed month (%s %d-%02d); continuing, rerun retries it",
                         product, g, yr, mo), title = "ERA5 download: a month failed",
                 priority = "default", tags = "warning")
        }
        if (n_row >= max_consecutive_failures) {
          stop(n_row, " requests in a row failed (CDS down?); stopping. Rerun later to resume.")
        }
      }
    }
    # Progress note every 10 years per product (~5 per product for 1979-present)
    if ((yr - years[1]) %% 10 == 9 && yr != years[length(years)]) {
      notify(sprintf("%s: through %d", product, yr), title = "ERA5 download: progress", priority = "low")
    }
  }
  if (length(failed) > 0) era5_log(product, " failed months (rerun to retry): ", paste(failed, collapse = ", "))
  write_data_readme(
    era5_path(product),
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
      "One file per group per month (GRIB or NetCDF per data_format), regular lon/lat grid as served (ERA5 0.25 deg, ERA5-Land 0.1 deg).\n",
      "ERA5-Land accumulations are running totals since 00 UTC; ERA5 accumulations cover the hour ending at valid_time.\n",
      "Progress log: ../download_log.txt.\n",
      "Limitations: coarse grid misses terrain detail; ERA5/ERA5-Land precipitation is weak in the desert, so use it ",
      "for patterns and timing, not local amounts; ERA5-Land soil moisture is a model product (no assimilation)."))
  invisible(failed)
}
