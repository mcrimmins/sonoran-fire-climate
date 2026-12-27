# Drought indices for daily data: SPI, SPEI and EDDI on any accumulation window, for every day.
#
# Pure functions on matrices, cells x days (one station = a matrix with one row), so the same code serves
# the 4 km grids (R/build_drought.R), stations and single points.
#
#   d <- drought_index("spi", rain, dates, window = 91)     # value on a day = the 91 days ending that day
#
# On each calendar day, the total of the last `window` days is compared with the totals ending on that same
# calendar day in the baseline years, and turned into a standard normal value (0 = median, +/-1 = about 1 year
# in 6 beyond it, +/-2 = about 1 in 44).
#   SPI   rain. Gamma distribution plus a chance of no rain. Positive = wet.
#   SPEI  rain minus reference evapotranspiration. Three-parameter log-logistic. Positive = wet.
#   EDDI  reference evapotranspiration alone. Ranks, no distribution. Positive = dry (thirsty air).
#
# Methods: SPI, McKee et al. 1993 with days without rain treated as in Stagge et al. 2015
# (doi:10.1002/joc.4267); SPEI, Vicente-Serrano et al. 2010 with unbiased moments (Begueria et al. 2014);
# EDDI, Hobbins et al. 2016 (Tukey plotting positions).

if (!exists("doy365")) source(here::here("R/seasons.R"))

# ---- Accumulation ---------------------------------------------------------------------

# Totals of the last w days, cells x days. NA until w days exist, and where more than max_missing of the days
# are missing; with fewer missing, the total is scaled up for them.
rolling_total <- function(x, w, max_missing = 0.02) {
  n <- ncol(x)
  out <- matrix(NA_real_, nrow(x), n)
  if (n < w) return(out)
  gaps <- is.na(x)
  any_gap <- any(gaps)
  if (any_gap) x[gaps] <- 0
  s <- rowSums(x[, seq_len(w), drop = FALSE])
  g <- if (any_gap) rowSums(gaps[, seq_len(w), drop = FALSE]) else 0
  for (j in w:n) {
    if (j > w) {
      s <- s + x[, j] - x[, j - w]
      if (any_gap) g <- g + gaps[, j] - gaps[, j - w]
    }
    out[, j] <- if (any_gap) ifelse(g > max_missing * w, NA, s * w / (w - g)) else s
  }
  out
}

# ---- Helpers ----------------------------------------------------------------------------

# Running mean over neighbouring calendar days (columns 1..365, around New Year), half days each side
smooth_doy <- function(m, half) {
  if (half == 0) return(m)
  n <- ncol(m)
  p <- m[, c((n - half + 1):n, seq_len(n), seq_len(half)), drop = FALSE]
  out <- m
  k <- 2 * half + 1
  s <- rowSums(p[, seq_len(k), drop = FALSE])
  out[, 1] <- s / k
  for (j in 2:n) { s <- s + p[, j + k - 1] - p[, j - 1]; out[, j] <- s / k }
  out
}

# Columns of the baseline years for each calendar day (Feb 29 is left out of the fit)
baseline_columns <- function(dates, years) {
  y <- as.integer(format(dates, "%Y"))
  ok <- y >= years[1] & y <= years[2] & format(dates, "%m-%d") != "02-29"
  split(which(ok), factor(doy365(dates)[ok], levels = 1:365))
}

to_normal <- function(p, limit = 3) pmin(pmax(stats::qnorm(p), -limit), limit)

# ---- SPI ------------------------------------------------------------------------------------

# Gamma parameters (maximum likelihood, Thom's formula) and the chance of no rain, per cell and calendar day.
# Totals under min_mm count as no rain. pool = neighbouring days on each side whose moments are averaged, to
# steady the fit from day to day. Needs at least min_wet years with rain, else NA.
spi_fit <- function(total, dates, years, pool = 7, min_mm = 1, min_wet = 10) {
  base <- baseline_columns(dates, years)
  z <- matrix(0, nrow(total), 365)
  n <- nz <- sx <- sl <- z
  for (d in 1:365) {
    v <- total[, base[[d]], drop = FALSE]
    has <- !is.na(v); wet <- has & v >= min_mm
    v[!wet] <- 0; l <- v; l[wet] <- log(v[wet])
    n[, d] <- rowSums(has); nz[, d] <- rowSums(wet); sx[, d] <- rowSums(v); sl[, d] <- rowSums(l)
  }
  n <- smooth_doy(n, pool); nz <- smooth_doy(nz, pool); sx <- smooth_doy(sx, pool); sl <- smooth_doy(sl, pool)
  few <- nz < min_wet
  A <- log(sx / nz) - sl / nz
  A[!few & A < 1e-4] <- 1e-4                      # totals nearly the same every year
  shape <- (1 + sqrt(1 + 4 * A / 3)) / (4 * A)
  shape[few] <- NA
  list(shape = shape, scale = sx / nz / shape, dry = (n - nz) / (n + 1), n = n, min_mm = min_mm)
}

spi_apply <- function(total, dates, fit) {
  d <- doy365(dates)
  out <- matrix(NA_real_, nrow(total), ncol(total))
  for (j in seq_along(dates)) {
    x <- total[, j]; k <- d[j]; p0 <- fit$dry[, k]
    p <- p0 + (1 - p0) * stats::pgamma(x, shape = fit$shape[, k], scale = fit$scale[, k])
    # no rain: the middle of the probability that no-rain years share
    none <- !is.na(x) & x < fit$min_mm
    n0 <- p0 * (fit$n[, k] + 1)
    p[none] <- ((n0 + 1) / (2 * (fit$n[, k] + 1)))[none]
    p[is.na(fit$shape[, k])] <- NA
    out[, j] <- to_normal(p)
  }
  out
}

# ---- SPEI --------------------------------------------------------------------------------------

# Log-logistic (generalized logistic) parameters from L-moments, per cell and calendar day
spei_fit <- function(total, dates, years, pool = 7, min_years = 20) {
  base <- baseline_columns(dates, years)
  nc <- nrow(total)
  b0 <- b1 <- b2 <- matrix(NA_real_, nc, 365)
  for (d in 1:365) {
    v <- total[, base[[d]], drop = FALSE]
    if (!ncol(v)) next
    n <- rowSums(!is.na(v)); n[n < min_years] <- NA
    row <- rep(seq_len(nc), ncol(v))
    v <- matrix(v[order(row, v)], nc, byrow = TRUE)       # each row sorted, missing last
    v[is.na(v)] <- 0
    j <- matrix(seq_len(ncol(v)) - 1, nc, ncol(v), byrow = TRUE)
    b0[, d] <- rowSums(v) / n
    b1[, d] <- rowSums(j * v) / (n * (n - 1))
    b2[, d] <- rowSums(j * (j - 1) * v) / (n * (n - 1) * (n - 2))
  }
  b0 <- smooth_doy(b0, pool); b1 <- smooth_doy(b1, pool); b2 <- smooth_doy(b2, pool)
  l2 <- 2 * b1 - b0
  k <- -(6 * b2 - 6 * b1 + b0) / l2                       # minus L-skewness
  k[!is.na(k) & abs(k) < 1e-6] <- 1e-6
  a <- l2 * sin(k * pi) / (k * pi)
  list(xi = b0 - a * (1 / k - pi / sin(k * pi)), alpha = a, k = k)
}

spei_apply <- function(total, dates, fit) {
  d <- doy365(dates)
  out <- matrix(NA_real_, nrow(total), ncol(total))
  for (j in seq_along(dates)) {
    k <- fit$k[, d[j]]
    u <- 1 - k * (total[, j] - fit$xi[, d[j]]) / fit$alpha[, d[j]]
    out[, j] <- to_normal(1 / (1 + pmax(u, 0)^(1 / k)))   # u <= 0: beyond the end of the distribution
  }
  out
}

# ---- EDDI ---------------------------------------------------------------------------------------

# Rank among the baseline years of the same calendar day, (rank - 0.33) / (n + 0.33). A day outside the baseline
# gets the half rank between the baseline years around it. With 30 years the largest value is about 2.0
# inside the baseline and 2.5 outside it.
eddi_rank <- function(total, dates, years, min_years = 20) {
  base <- baseline_columns(dates, years)
  d <- doy365(dates)
  out <- matrix(NA_real_, nrow(total), ncol(total))
  for (k in unique(d)) {
    cols <- which(d == k)
    x <- total[, cols, drop = FALSE]
    below <- same <- matrix(0, nrow(x), ncol(x)); n <- numeric(nrow(x))
    for (b in base[[k]]) {
      v <- total[, b]; ok <- !is.na(v); v[!ok] <- Inf
      below <- below + (v < x); same <- same + (v == x); n <- n + ok
    }
    n[n < min_years] <- NA
    r <- below + 0.5 * same + 0.5
    out[, cols] <- to_normal((r - 0.33) / (n + 0.33))
  }
  out
}

# ---- One call ---------------------------------------------------------------------------------------

# index: "spi" (x = rain), "spei" (x = rain minus reference evapotranspiration) or "eddi" (x = reference
# evapotranspiration), x in mm per day, cells x days, dates without gaps. baseline = first and last year.
drought_index <- function(index, x, dates, window, baseline = load_config()$drought$baseline_years, pool = NULL) {
  dates <- as.Date(dates)
  if (is.null(dim(x))) x <- matrix(x, 1)
  if (ncol(x) != length(dates) || any(diff(as.numeric(dates)) != 1)) stop("drought_index: one column per day, no days left out")
  pool <- pool %||% load_config()$drought$pool_days %||% 7
  total <- rolling_total(x, window)
  switch(index,
         spi = spi_apply(total, dates, spi_fit(total, dates, baseline, pool)),
         spei = spei_apply(total, dates, spei_fit(total, dates, baseline, pool)),
         eddi = eddi_rank(total, dates, baseline),
         stop("index must be spi, spei or eddi, not ", index))
}

# Reference evapotranspiration from temperature only (Hargreaves-Samani, mm/day), for stations without humidity,
# wind and sun. tmax, tmin in C (vectors), lat in degrees.
hargreaves_pet <- function(tmax, tmin, dates, lat) {
  j <- as.integer(format(as.Date(dates), "%j")); phi <- lat * pi / 180
  dr <- 1 + 0.033 * cos(2 * pi * j / 365); dec <- 0.409 * sin(2 * pi * j / 365 - 1.39)
  ws <- acos(-tan(phi) * tan(dec))
  ra <- 24 * 60 / pi * 0.0820 * dr * (ws * sin(phi) * sin(dec) + cos(phi) * cos(dec) * sin(ws))   # MJ/m2/day
  pmax(0, 0.0023 * 0.408 * ra * ((tmax + tmin) / 2 + 17.8) * sqrt(pmax(tmax - tmin, 0)))
}
