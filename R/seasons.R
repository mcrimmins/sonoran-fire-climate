# Season definitions, shared by every analysis that needs seasons.
#
# The definitions live in seasons.yml (dates, year-to-year rules, fire year). Change them there, never
# in an analysis. Older versions stay in the file, so any result can be repeated under another version.
#
#   source(here::here("R/seasons.R"))
#   season_of(as.Date("2024-05-20"))                     # season of a date, calendar definition
#   season_windows(2001:2024)                            # start and end of every season
#   season_windows(2001:2024, moving = TRUE)             # the same with each year's own dates
#   season_of(dates, windows = season_windows(2001:2024, moving = TRUE))
#   season_of(dates, version = "...")                    # another version in seasons.yml
#
# Season year = the calendar year the season ends in: the cool season of late 2023 to spring 2024 is 2024.
# Year-specific dates come from <processed_dir>/seasons/season_dates_<version>.csv, written by
# R/run_seasons.R; without that file only the calendar definition works.

source(here::here("R/setup.R"))

# ---- Definitions ------------------------------------------------------------------

seasons_file <- function() here::here("seasons.yml")

load_seasons <- function(version = NULL, file = seasons_file()) {
  s <- yaml::read_yaml(file)
  version <- version %||% s$active
  v <- s$versions[[version]]
  if (is.null(v)) stop("seasons.yml has no version '", version, "'. It has: ",
                       paste(names(s$versions), collapse = ", "))
  d <- do.call(rbind, lapply(v$seasons, function(x) data.frame(key = x$key, name = x$name, start = x$start,
                                                              colour = x$colour %||% "grey70")))
  d$doy <- md_doy(d$start)
  if (anyDuplicated(d$key) || anyDuplicated(d$doy)) stop("seasons.yml ", version, ": seasons must have different keys and starts")
  if (sum(diff(c(d$doy, d$doy[1])) < 0) != 1) stop("seasons.yml ", version, ": list the seasons in calendar order")
  v$table <- d
  v$version <- version
  v$analysis <- s$analysis
  v$analysis$n_seasons <- nrow(d)                # the best split is found for as many seasons as this version has
  v
}

# "MM-DD" -> day of a 365-day year (Feb 29 counts as Feb 28), and back
md_doy <- function(md) as.integer(format(as.Date(paste0("2001-", sub("^02-29$", "02-28", md))), "%j"))
doy_md <- function(doy, fmt = "%b %-d") format(as.Date("2000-12-31") + ((round(doy) - 1) %% 365 + 1), fmt)
# Day of a 365-day year for dates, so a calendar date has the same number in every year
doy365 <- function(date) md_doy(format(as.Date(date), "%m-%d"))

# Signed difference a - b in days around the year (-182 to 182)
doy_diff <- function(a, b) (a - b + 182) %% 365 - 182

# ---- Seasons for dates --------------------------------------------------------------

# One row per season and season year: start, end. moving = TRUE replaces the calendar starts by each
# year's own where the version has a rule and the year has a date; moved says which were replaced.
# dates: table of year-specific starts (season, year of the start, date); default = the file on disk.
season_windows <- function(years, moving = FALSE, version = NULL, dates = NULL) {
  v <- load_seasons(version)
  k <- v$table
  y <- (min(years) - 2):(max(years) + 1)
  w <- expand.grid(i = seq_len(nrow(k)), start_year = y)
  w <- data.frame(season = k$key[w$i], start_year = w$start_year,
                  start = as.Date(paste0(w$start_year, "-", k$start[w$i])), moved = FALSE)
  if (moving) {
    if (is.null(dates)) {
      f <- season_dates_file(v$version)
      if (!file.exists(f)) stop("No year-specific dates yet: run Rscript R/run_seasons.R (", basename(f), " is missing)")
      dates <- utils::read.csv(f, stringsAsFactors = FALSE)
    }
    m <- match(paste(w$season, w$start_year), paste(dates$season, dates$year))
    new <- as.Date(dates$date[m])
    w$moved <- !is.na(new)
    w$start[w$moved] <- new[w$moved]
  }
  w <- w[order(w$start_year, match(w$season, k$key[order(k$doy)])), ]
  if (any(diff(as.numeric(w$start)) <= 0)) stop("Year-specific season starts are out of order")
  w$end <- c(w$start[-1] - 1, NA)
  w <- w[!is.na(w$end), ]
  w$season_year <- as.integer(format(w$end, "%Y"))
  w$days <- as.integer(w$end - w$start) + 1L
  w$season <- factor(w$season, levels = k$key)
  w <- w[w$season_year %in% years, c("season", "season_year", "start", "end", "days", "moved")]
  rownames(w) <- NULL
  w
}

season_dates_file <- function(version = load_seasons()$version)
  processed_path("seasons", paste0("season_dates_", version, ".csv"))

# Season of each date (factor in seasons.yml order). windows = a season_windows() table, for year-specific dates.
season_of <- function(date, version = NULL, windows = NULL) {
  date <- as.Date(date)
  k <- load_seasons(version)$table
  if (!is.null(windows)) {
    windows <- windows[order(windows$start), ]
    i <- findInterval(as.numeric(date), as.numeric(windows$start))
    i[i == 0] <- NA
    i[!is.na(i) & date > windows$end[i]] <- NA
    return(factor(as.character(windows$season)[i], levels = k$key))
  }
  factor(k$key[season_index(doy365(date), k$doy)], levels = k$key)
}

# Which season (position in starts) each day of year falls in; starts = first days, in any order
season_index <- function(doy, starts) {
  o <- order(starts)
  i <- findInterval(doy, starts[o])
  i[i == 0] <- length(starts)
  o[i]
}

# Year a date's season ends in
season_year <- function(date, version = NULL) {
  date <- as.Date(date)
  k <- load_seasons(version)$table
  y <- as.integer(format(date, "%Y"))
  last <- which.max(k$doy)                       # the season running over New Year
  y + as.integer(doy365(date) >= k$doy[last] & k$doy[last] != 1)
}

# ---- Finding seasons in a climatology --------------------------------------------------

# Running mean around the year (x = one value per bin of the year), n bins wide (odd)
smooth_circular <- function(x, n) {
  h <- (n - 1) %/% 2
  if (h == 0) return(x)
  m <- length(x)
  y <- c(x[(m - h + 1):m], x, x[1:h])
  as.numeric(stats::filter(y, rep(1 / n, n)))[(h + 1):(h + m)]
}

# Split the year into k runs of consecutive bins that are as uniform as possible inside: the least
# total squared distance from each run's mean, over all placements of the k starts (exact search).
# X = bins x variables, already standardized. min_bins = shortest season allowed.
# Returns list(starts = first bin of each run, explained = share of the variance between runs).
segment_year <- function(X, k, min_bins = 6) {
  X <- as.matrix(X); n <- nrow(X)
  XX <- rbind(X, X)
  cs <- rbind(0, apply(XX, 2, cumsum)); cq <- c(0, cumsum(rowSums(XX^2)))
  # cost[a, l] = squared distance of the run starting at bin a with l bins
  cost <- matrix(Inf, n, n)
  for (l in min_bins:n) {
    a <- seq_len(n)
    s <- cs[a + l, , drop = FALSE] - cs[a, , drop = FALSE]
    cost[, l] <- cq[a + l] - cq[a] - rowSums(s^2) / l
  }
  total <- cost[1, n]
  if (k == 1) return(list(starts = 1L, explained = 0))
  best <- list(value = Inf)
  for (r in seq_len(n)) {                       # r = start of the first run
    # f[j] = least cost of covering bins r .. r + j - 1; at[m, j] = length of the last run
    f <- cost[r, ]
    at <- matrix(NA_integer_, k, n)
    for (m in 2:k) {
      g <- rep(Inf, n)
      for (j in (m * min_bins):n) {
        l <- min_bins:(j - (m - 1) * min_bins)
        v <- f[j - l] + cost[cbind((r + j - l - 1) %% n + 1, l)]
        i <- which.min(v); g[j] <- v[i]; at[m, j] <- l[i]
      }
      f <- g
    }
    if (f[n] < best$value - 1e-9) {
      j <- n; st <- integer(k)
      for (m in k:2) { j <- j - at[m, j]; st[m] <- (r + j - 1) %% n + 1L }
      st[1] <- r
      best <- list(value = f[n], starts = sort(st))
    }
  }
  list(starts = as.integer(best$starts), explained = 1 - best$value / total)
}

# 5-day period (1..73) that begins nearest to a day of year
nearest_pentad <- function(doy) as.integer(round((doy - 1) / 5) %% 73) + 1L

# Share of the variance of X (bins x variables) that lies between seasons with these first bins
split_explained <- function(X, starts) {
  g <- season_index(seq_len(nrow(X)), starts)
  within <- sum(apply(X, 2, function(x) sum((x - stats::ave(x, g))^2)))
  1 - within / sum(sweep(X, 2, colMeans(X))^2)
}

# ---- Each year's own dates ----------------------------------------------------------------

# First day in a window when x stays on the far side of a threshold for hold days in a row.
# date, x = daily series; from, to = Dates; direction = "up" or "down". NA if it never does.
first_crossing <- function(date, x, threshold, direction = c("up", "down"), from, to, hold = 5) {
  direction <- match.arg(direction)
  i <- which(date >= from & date <= to + hold - 1)
  if (length(i) < hold) return(as.Date(NA))
  ok <- if (direction == "up") x[i] >= threshold else x[i] <= threshold
  ok[is.na(ok)] <- FALSE
  run <- stats::filter(as.numeric(ok), rep(1, hold), sides = 1)      # days on the far side, ending here
  j <- which(run >= hold - 1e-9)
  if (!length(j)) return(as.Date(NA))
  d <- date[i][j[1] - hold + 1]
  if (d > to) as.Date(NA) else d
}

# Trailing mean of the last n days
trailing_mean <- function(x, n) as.numeric(stats::filter(x, rep(1 / n, n), sides = 1))
