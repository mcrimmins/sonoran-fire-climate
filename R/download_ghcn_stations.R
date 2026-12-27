# Daily rain and temperature at long-running stations in the study area, from NOAA's GHCN-Daily (NCEI data service, no
# login). Used to try out daily indices (analyses/04) on measured records before making them on the grid.
#
#   source("R/download_ghcn_stations.R")
#   get_ghcn_stations()                     # config.yml daily_indices: stations; keeps files newer than refresh_days
#   s <- read_ghcn_stations()               # date, station, ppt (mm), tmax, tmin (C), filled (TRUE = from a neighbour)

source(here::here("R/setup.R"))

ghcn_file <- function(id) data_path("ghcn_stations", paste0(id, ".csv"))

get_ghcn_stations <- function(overwrite = FALSE) {
  s <- load_config()$daily_indices
  dir.create(data_path("ghcn_stations"), recursive = TRUE, showWarnings = FALSE)
  for (st in s$stations) {
    f <- ghcn_file(st$id)
    if (!overwrite && file.exists(f) && difftime(Sys.time(), file.mtime(f), units = "days") < s$refresh_days) next
    url <- sprintf(paste0("https://www.ncei.noaa.gov/access/services/data/v1?dataset=daily-summaries&stations=%s&startDate=%s",
                          "&endDate=%s&dataTypes=PRCP,TMAX,TMIN&units=metric&format=csv"), st$id, s$start_date, Sys.Date())
    tmp <- paste0(f, ".part")
    ok <- tryCatch(utils::download.file(url, tmp, quiet = TRUE) == 0, error = function(e) FALSE, warning = function(w) FALSE)
    x <- if (ok) tryCatch(utils::read.csv(tmp), error = function(e) NULL)
    if (!all(c("DATE", "PRCP", "TMAX", "TMIN") %in% names(x)) || nrow(x) < 1000) {
      unlink(tmp)
      if (!file.exists(f)) stop("No data for ", st$name, " (", st$id, ") from NCEI")
      warning(st$name, ": download failed, keeping the older copy"); next
    }
    file.rename(tmp, f)
    message(st$name, ": ", nrow(x), " days to ", max(x$DATE))
    Sys.sleep(1)
  }
  write_data_readme(data_path("ghcn_stations"), "Daily station records (GHCN-Daily)", "https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-daily",
                    "as downloaded", call = "R/download_ghcn_stations.R")
  invisible(TRUE)
}

# All stations on the same days. Gaps are filled from the nearest station with a value: rain as measured there,
# temperature shifted by the two stations' mean difference in that calendar month.
read_ghcn_stations <- function() {
  s <- load_config()$daily_indices
  st <- do.call(rbind, lapply(s$stations, as.data.frame))
  x <- lapply(st$id, function(i) utils::read.csv(ghcn_file(i), stringsAsFactors = FALSE))
  # to the last day that at least half of the stations have reported
  last <- sort(as.Date(vapply(x, function(d) max(d$DATE[!is.na(d$PRCP) & !is.na(d$TMAX)]), "")), decreasing = TRUE)[ceiling(nrow(st) / 2)]
  dates <- seq(as.Date(s$start_date), last, by = "day"); mon <- format(dates, "%m")
  get <- function(v) vapply(x, function(d) as.numeric(d[[v]][match(format(dates), d$DATE)]), numeric(length(dates)))
  km <- as.matrix(stats::dist(cbind(st$lon * cos(33.5 * pi / 180), st$lat))) * 111
  fill <- function(m, shift) {
    out <- m
    for (i in seq_len(ncol(m))) for (j in order(km[i, ])[-1]) {
      gap <- is.na(out[, i]) & !is.na(m[, j])
      if (!any(gap)) next
      d <- if (shift) tapply(m[, i] - m[, j], mon, mean, na.rm = TRUE)[mon] else 0
      out[gap, i] <- (m[, j] + d)[gap]
    }
    out
  }
  raw <- list(ppt = get("PRCP"), tmax = get("TMAX"), tmin = get("TMIN"))
  bad <- !is.na(raw$tmax) & !is.na(raw$tmin) & raw$tmin > raw$tmax
  raw$tmax[bad] <- NA; raw$tmin[bad] <- NA
  full <- list(ppt = fill(raw$ppt, FALSE), tmax = fill(raw$tmax, TRUE), tmin = fill(raw$tmin, TRUE))
  full$tmin <- pmin(full$tmin, full$tmax)
  list(stations = st, dates = dates, ppt = t(full$ppt), tmax = t(full$tmax), tmin = t(full$tmin),
       filled = colMeans(is.na(raw$ppt) | is.na(raw$tmax) | is.na(raw$tmin)))
}
