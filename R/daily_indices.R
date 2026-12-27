# Indices that follow temperature and rain day by day, to describe how a season unfolds and not only how much rain or
# heat it had. CANDIDATES to discuss (analyses/04). They describe weather and climate: "growth" means weather that
# suits growth, not measured plants.
#
# Matrices are cells x days, as in R/drought_indices.R, so stations and grids use the same code. Every index on a day uses
# only that day and earlier ones, so it can be followed in real time. Settings: config.yml daily_indices.
#
#   soil_wetness()     water in a shallow soil layer: filled by rain, emptied faster on hot days (0 to 1)
#   growth_days()      how good a day is for growth: soil wet enough and nights not too cold (0 to 1)
#   growth_memory()    growth days so far, with older ones fading: a stand-in for fine fuel left standing
#   drying_clock()     evapotranspiration demand added up since the soil last dried out (mm)
#   heat_clock()       how many days ahead of a normal year the season's warmth is
#   wet_then_dry()     high growth memory and unusually thirsty air at the same time (0 to 100)
#   drying_speed()     change in the 30-day EDDI over four weeks: fast (flash) drying
#   rain_rhythm()      per season: number and size of soaking rains, middle date, longest gap, first germinating rain
#   lookalike_years()  earlier years whose season unfolded most like this one up to a date

source(here::here("R/drought_indices.R"))

ramp01 <- function(x, lo, hi) pmin(pmax((x - lo) / (hi - lo), 0), 1)
daily_settings <- function() load_config()$daily_indices

# ---- Daily states -----------------------------------------------------------------------------

soil_wetness <- function(ppt, pet, capacity = daily_settings()$soil_mm) {
  w <- numeric(nrow(ppt)); out <- ppt
  for (j in seq_len(ncol(ppt))) {
    w <- pmin(w + ppt[, j], capacity)
    w <- w * exp(-pet[, j] / capacity)          # losses slow down as the soil dries
    out[, j] <- w / capacity
  }
  out
}

growth_days <- function(wet, tmin, s = daily_settings())
  ramp01(wet, s$wet_ramp[1], s$wet_ramp[2]) * ramp01(tmin, s$tmin_ramp[1], s$tmin_ramp[2])

growth_memory <- function(growth, fade_days = daily_settings()$fade_days) {
  m <- numeric(nrow(growth)); out <- growth
  for (j in seq_len(ncol(growth))) { m <- m * exp(-1 / fade_days) + growth[, j]; out[, j] <- m }
  out
}

drying_clock <- function(wet, pet, dry_below = daily_settings()$wet_ramp[1]) {
  k <- numeric(nrow(wet)); out <- wet
  for (j in seq_len(ncol(wet))) { k <- ifelse(wet[, j] >= dry_below, 0, k + pet[, j]); out[, j] <- k }
  out
}

# Normal value of a daily series for each calendar day (cells x 365), smoothed over 31 days
normal_year <- function(x, dates, years) {
  b <- baseline_columns(dates, years)
  smooth_doy(vapply(b, function(j) rowMeans(x[, j, drop = FALSE]), numeric(nrow(x))) |> matrix(nrow(x)), 15)
}

# Warmth above base_c added up from start (MM-DD) and compared with the normal year: the calendar day by which a
# normal year has gathered as much warmth, minus today. +10 = ten days ahead.
heat_clock <- function(tmean, dates, years, s = daily_settings()) {
  heat <- pmax(tmean - s$heat_base_c, 0); dim(heat) <- dim(tmean)
  nrm <- normal_year(heat, dates, years)
  first <- md_doy(s$heat_start); d <- doy365(dates); feb29 <- format(dates, "%m-%d") == "02-29"
  out <- matrix(NA_real_, nrow(heat), ncol(heat))
  use <- first:365
  for (i in seq_len(nrow(heat))) {
    cn <- cumsum(nrm[i, use])
    for (y in unique(format(dates, "%Y"))) {
      j <- which(format(dates, "%Y") == y & d >= first)
      if (!length(j) || d[j[1]] != first) next
      day <- stats::approx(cn, use, xout = cumsum(ifelse(feb29[j], 0, heat[i, j])), rule = 2, ties = "ordered")$y
      out[i, j] <- day - d[j]
    }
  }
  # the first two months compare small sums; the last ones run past the end of the normal year
  out[, d < first + 59 | d > 334] <- NA
  out
}

# Percentile (0 to 100) among the baseline years on the same calendar day
day_percentile <- function(x, dates, years) 100 * stats::pnorm(eddi_rank(x, dates, years))

wet_then_dry <- function(memory, eddi30, dates, years)
  sqrt(day_percentile(memory, dates, years) * 100 * stats::pnorm(eddi30))

drying_speed <- function(eddi30, days = 28) {
  out <- eddi30; out[] <- NA
  j <- (days + 1):ncol(eddi30)
  out[, j] <- eddi30[, j] - eddi30[, j - days]
  out
}

# All of them for a set of cells or stations
daily_states <- function(ppt, tmax, tmin, pet, dates, years = load_config()$drought$baseline_years, s = daily_settings()) {
  o <- list(wet = soil_wetness(ppt, pet, s$soil_mm))
  o$growth <- growth_days(o$wet, tmin, s)
  o$memory <- growth_memory(o$growth, s$fade_days)
  o$drying <- drying_clock(o$wet, pet, s$wet_ramp[1])
  o$heat <- heat_clock((tmax + tmin) / 2, dates, years, s)
  o$eddi30 <- drought_index("eddi", pet, dates, 30, years)
  o$speed <- drying_speed(o$eddi30, s$speed_days)
  o$wtd <- wet_then_dry(o$memory, o$eddi30, dates, years)
  # the first two years are still filling the memory
  o$memory[, seq_len(730)] <- NA; o$wtd[, seq_len(730)] <- NA
  o
}

# ---- Once per season ---------------------------------------------------------------------------------

# Rain spells of one series: wet days (>= 1 mm) with at most one dry day between them. Returns first, last (positions), mm.
rain_spells <- function(p, wet_mm = 1) {
  i <- which(!is.na(p) & p >= wet_mm)
  if (!length(i)) return(data.frame(first = integer(), last = integer(), mm = numeric()))
  g <- cumsum(c(1, diff(i) > 2))
  data.frame(first = as.integer(tapply(i, g, min)), last = as.integer(tapply(i, g, max)), mm = as.numeric(tapply(p[i], g, sum)))
}

# p, dates = one series; from, to = first and last days of the seasons (vectors of the same length)
rain_rhythm <- function(p, dates, from, to, s = daily_settings()) {
  one <- function(a, b) {
    j <- which(dates >= a & dates <= b)
    if (length(j) < as.integer(b - a) + 1) return(data.frame(total = NA, soaks = NA, biggest_share = NA, middle = NA, longest_gap = NA, germination = as.Date(NA)))
    q <- p[j]; d <- dates[j]; e <- rain_spells(q); tot <- sum(q, na.rm = TRUE)
    soak <- e[e$mm >= s$soak_mm, ]
    edge <- c(a - 1, d[soak$first], b + 1); leave <- c(a - 1, d[soak$last])
    # germinating rain: a spell of at least germinate_mm that starts inside the germination dates
    md <- format(d[e$first], "%m-%d"); g <- which(e$mm >= s$germinate_mm & md >= s$germinate_dates[1] & md <= s$germinate_dates[2])
    data.frame(total = tot, soaks = nrow(soak), biggest_share = if (tot > 0) max(e$mm, 0) / tot else NA,
               middle = if (tot > 0) which(cumsum(q) >= tot / 2)[1] else NA,
               longest_gap = max(as.integer(edge[-1] - leave) - 1), germination = if (length(g)) d[e$first[g[1]]] else as.Date(NA))
  }
  cbind(from = from, to = to, do.call(rbind, Map(function(a, b) one(as.Date(a), as.Date(b)), as.character(from), as.character(to))))
}

# ---- Look-alike years -----------------------------------------------------------------------------------

# tracks = named list of daily series (one value per day; give standard normal or otherwise comparable units). The
# last `span` days up to `date` are compared with the same calendar days of every earlier or later year, in weekly
# steps. Returns years by distance (root mean square difference; 0 = identical), nearest first.
lookalike_years <- function(tracks, dates, date = max(dates), span = 270, years = NULL) {
  date <- as.Date(date)
  same_day <- function(y) { x <- as.Date(sprintf("%d-%s", y, sub("02-29", "02-28", format(date, "%m-%d")))); x }
  y0 <- as.integer(format(date, "%Y"))
  if (is.null(years)) years <- setdiff(as.integer(format(min(dates), "%Y")):as.integer(format(max(dates), "%Y")), y0)
  back <- seq(0, span, by = 7)
  now <- vapply(tracks, function(x) x[match(date - back, dates)], numeric(length(back)))
  d <- vapply(years, function(y) {
    then <- vapply(tracks, function(x) x[match(same_day(y) - back, dates)], numeric(length(back)))
    v <- (now - then)^2
    if (mean(is.na(v)) > 0.2) NA else sqrt(mean(v, na.rm = TRUE))
  }, 0)
  o <- data.frame(year = years, distance = d)
  o <- o[!is.na(o$distance), ]
  o[order(o$distance), ]
}
