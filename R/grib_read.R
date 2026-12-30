# Read ERA5 GRIB files without GDAL. Base R only, so it is safe in forked workers.
#
# Why not terra: CDS puts the K index and Total Totals as GRIB2 messages inside GRIB1 files, and terra skips them
# without an error. This reader goes through the messages one by one, takes both editions, and identifies each field by
# the parameter number and valid time in its own header, never by its position in the file. Values stay in the units
# ECMWF stores (temperatures in K; GDAL would turn them into Celsius).
#
# It handles what CDS sends for ERA5: regular lon/lat grids, simple packing, missing values as a bitmap. Any other
# packing gives an error when that field is read (grib_field()), not wrong values.
#
#   g <- grib_open(path)                         # g$index: one row per field (param, level, time, ...)
#   grib_field(g, 1)                             # values of field 1, west to east, then north to south
#   grib_matrix(g, "128.167")                    # cells x times for one parameter (2 m temperature)
# param: "<table>.<number>" for GRIB1 (ECMWF tables), "g2.<discipline>.<category>.<number>" for GRIB2.
# time: seconds since 1970-01-01 UTC at which the field is valid (the end of the hour for accumulations).

grib_uint <- function(b) sum(as.numeric(b) * 256^((length(b) - 1):0))
# GRIB integers keep the sign in the first bit
grib_sint <- function(b) { x <- grib_uint(b); top <- 256^length(b) / 2; if (x >= top) top - x else x }
grib_ibm <- function(b) {
  a <- as.integer(b[1]); s <- if (a >= 128) -1 else 1
  s * grib_uint(b[2:4]) / 2^24 * 16^((a %% 128) - 64)
}
# hours per time unit code (minute, hour, day, 3, 6 and 12 hours)
grib_unit_hours <- function(u) {
  h <- c(`0` = 1 / 60, `1` = 1, `2` = 24, `10` = 3, `11` = 6, `12` = 12)[as.character(u)]
  if (is.na(h)) stop("GRIB time unit ", u, " not handled")
  unname(h)
}
grib_time <- function(y, m, d, h, mi) as.numeric(ISOdatetime(y, m, d, h, mi, 0, tz = "UTC"))

# Header of the GRIB1 message at byte p (1-based) of raw vector x
grib1_header <- function(x, p) {
  s <- p + 8                                                     # product section
  b <- as.integer(x[s:(s + 27)])
  flag <- b[8]
  if (flag < 128) stop("GRIB1 field without a grid description")
  g <- s + grib_uint(b[1:3])                                     # grid section
  if (as.integer(x[g + 5]) != 0) stop("GRIB1 grid is not a regular lon/lat grid")
  next_s <- g + grib_uint(x[g:(g + 2)])
  bitmap <- if (bitwAnd(flag, 64L) > 0) { m <- next_s; next_s <- m + grib_uint(x[m:(m + 2)]); m } else NA
  d <- next_s                                                    # data section
  step <- switch(as.character(b[21]), `0` = b[19], `1` = 0, `10` = b[19] * 256 + b[20],
                 `2` = , `3` = , `4` = , `5` = b[20], stop("GRIB1 time range ", b[21], " not handled"))
  base <- c((b[25] - 1) * 100 + b[13], b[14:17])
  nb <- as.integer(x[d + 3])
  list(edition = 1, param = paste0(b[4], ".", b[9]), level = if (b[10] == 100) grib_uint(b[11:12]) else 0,
       base = base, step_h = step * grib_unit_hours(b[18]),
       ni = grib_uint(x[(g + 6):(g + 7)]), nj = grib_uint(x[(g + 8):(g + 9)]),
       lat1 = grib_sint(x[(g + 10):(g + 12)]) / 1e3, lon1 = grib_sint(x[(g + 13):(g + 15)]) / 1e3,
       lat2 = grib_sint(x[(g + 17):(g + 19)]) / 1e3, lon2 = grib_sint(x[(g + 20):(g + 22)]) / 1e3,
       scan = as.integer(x[g + 27]),
       simple = nb < 64, bits = as.integer(x[d + 10]), ref = grib_ibm(x[(d + 6):(d + 9)]),
       e = grib_sint(x[(d + 4):(d + 5)]), d = grib_sint(b[27:28]),
       data = d + 11, data_len = grib_uint(x[d:(d + 2)]) - 11, bitmap = if (is.na(bitmap)) NA else bitmap + 6)
}

grib2_header <- function(x, p) {
  end <- p + grib_uint(x[(p + 8):(p + 15)]) - 4
  h <- list(edition = 2, bitmap = NA)
  disc <- as.integer(x[p + 6]); s <- p + 16; seen <- 0
  while (s < end) {
    len <- grib_uint(x[s:(s + 3)]); n <- as.integer(x[s + 4])
    if (n == 4) seen <- seen + 1
    if (seen > 1) stop("GRIB2 message with several fields not handled")
    if (n == 1) h$base <- c(grib_uint(x[(s + 12):(s + 13)]), as.integer(x[(s + 14):(s + 17)]))
    if (n == 3) {
      if (grib_uint(x[(s + 12):(s + 13)]) != 0) stop("GRIB2 grid is not a regular lon/lat grid")
      h$ni <- grib_uint(x[(s + 30):(s + 33)]); h$nj <- grib_uint(x[(s + 34):(s + 37)])
      h$lat1 <- grib_sint(x[(s + 46):(s + 49)]) / 1e6; h$lon1 <- grib_sint(x[(s + 50):(s + 53)]) / 1e6
      h$lat2 <- grib_sint(x[(s + 55):(s + 58)]) / 1e6; h$lon2 <- grib_sint(x[(s + 59):(s + 62)]) / 1e6
      h$scan <- as.integer(x[s + 71])
    }
    if (n == 4) {
      if (grib_uint(x[(s + 7):(s + 8)]) != 0) stop("GRIB2 field is not an instantaneous one: not handled")
      h$param <- paste("g2", disc, as.integer(x[s + 9]), as.integer(x[s + 10]), sep = ".")
      h$step_h <- grib_sint(x[(s + 18):(s + 21)]) * grib_unit_hours(as.integer(x[s + 17]))
      h$level <- if (as.integer(x[s + 22]) == 100) grib_uint(x[(s + 24):(s + 27)]) / 100 else 0
    }
    if (n == 5) {
      h$simple <- grib_uint(x[(s + 9):(s + 10)]) == 0
      h$ref <- readBin(x[(s + 11):(s + 14)], "numeric", 1, size = 4, endian = "big")
      h$e <- grib_sint(x[(s + 15):(s + 16)]); h$d <- grib_sint(x[(s + 17):(s + 18)]); h$bits <- as.integer(x[s + 19])
    }
    if (n == 6) {
      b <- as.integer(x[s + 5])
      if (b == 0) h$bitmap <- s + 6 else if (b != 255) stop("GRIB2 bitmap type ", b, " not handled")
    }
    if (n == 7) { h$data <- s + 5; h$data_len <- len - 5 }
    s <- s + len
  }
  h
}

grib_open <- function(path) {
  x <- readBin(path, "raw", file.size(path)); n <- length(x); p <- 1; out <- list()
  magic <- charToRaw("GRIB")
  while (p + 15 <= n) {
    if (!identical(x[p:(p + 3)], magic)) {                       # padding between messages
      hit <- grepRaw(magic, x, offset = p, fixed = TRUE)
      if (!length(hit)) break
      p <- hit
    }
    ed <- as.integer(x[p + 7])
    len <- if (ed == 1) grib_uint(x[(p + 4):(p + 6)]) else if (ed == 2) grib_uint(x[(p + 8):(p + 15)]) else 0
    if (len < 16 || p + len - 1 > n) stop(basename(path), ": file is cut off or damaged at byte ", p)
    if (!identical(x[(p + len - 4):(p + len - 1)], charToRaw("7777"))) stop(basename(path), ": damaged field at byte ", p)
    out[[length(out) + 1]] <- if (ed == 1) grib1_header(x, p) else grib2_header(x, p)
    p <- p + len
  }
  if (!length(out)) stop(basename(path), ": no GRIB fields")
  num <- function(k) vapply(out, function(h) as.numeric(h[[k]]), 0)
  b <- vapply(out, function(h) as.numeric(h$base), numeric(5))
  idx <- data.frame(edition = num("edition"), param = vapply(out, `[[`, "", "param"), level = num("level"),
                    time = grib_time(b[1, ], b[2, ], b[3, ], b[4, ], b[5, ]) + 3600 * num("step_h"),
                    simple = vapply(out, `[[`, NA, "simple"))
  for (k in c("ni", "nj", "lat1", "lon1", "lat2", "lon2", "scan", "bits", "ref", "e", "d", "data", "data_len", "bitmap")) idx[[k]] <- num(k)
  grid <- unique(data.frame(idx[c("ni", "nj", "scan")], round(idx[c("lat1", "lat2")], 3), round(idx[c("lon1", "lon2")] %% 360, 3)))
  if (nrow(grid) != 1) stop(basename(path), ": fields on different grids")
  if (grid$scan != 0) stop(basename(path), ": unexpected order of the grid cells")
  list(path = path, raw = x, index = idx, grid = grid)
}

# Unsigned integers of any width up to 32 bits
grib_unpack <- function(b, bits, n) {
  if (bits == 16) return(readBin(b, "integer", n, size = 2, signed = FALSE, endian = "big"))
  if (bits %% 8 == 0) {
    k <- bits / 8
    return(as.vector(256^((k - 1):0) %*% matrix(as.numeric(b[seq_len(n * k)]), k)))
  }
  m <- matrix(as.integer(rawToBits(b)), 8)[8:1, , drop = FALSE]
  as.vector(2^((bits - 1):0) %*% matrix(m[seq_len(n * bits)], bits))
}

grib_field <- function(g, i) {
  h <- g$index[i, ]
  if (!h$simple) stop(basename(g$path), ": ", h$param, " uses a packing this reader doesn't handle")
  n <- h$ni * h$nj; have <- rep(TRUE, n)
  if (!is.na(h$bitmap)) {
    b <- g$raw[h$bitmap + seq_len(ceiling(n / 8)) - 1]
    have <- (as.integer(matrix(as.integer(rawToBits(b)), 8)[8:1, ]) == 1L)[seq_len(n)]
  }
  k <- sum(have); v <- rep(NA_real_, n)
  if (k == 0) return(v)
  if (h$bits > 0 && ceiling(k * h$bits / 8) > h$data_len) stop(basename(g$path), ": field ", i, " is shorter than its grid")
  z <- if (h$bits == 0) 0 else grib_unpack(g$raw[h$data + seq_len(ceiling(k * h$bits / 8)) - 1], h$bits, k)
  v[have] <- (h$ref + z * 2^h$e) / 10^h$d
  v
}

# Rows of the index for one parameter, in time order, one per time. level (hPa) is needed when the file has several.
grib_rows <- function(g, param, level = NULL) {
  i <- which(g$index$param %in% param & (if (is.null(level)) TRUE else g$index$level == level))
  if (length(unique(g$index$level[i])) > 1) stop(basename(g$path), ": ", param, " is there at several levels; say which")
  i <- i[order(g$index$time[i])]
  i[!duplicated(g$index$time[i], fromLast = TRUE)]
}

# Cells x times; attribute "time" holds the valid times. cells: keep only these.
grib_matrix <- function(g, param, level = NULL, from = -Inf, to = Inf, cells = NULL) {
  i <- grib_rows(g, param, level); t <- g$index$time[i]; i <- i[t >= from & t <= to]
  n <- if (is.null(cells)) g$grid$ni * g$grid$nj else length(cells)
  m <- vapply(i, function(j) { v <- grib_field(g, j); if (is.null(cells)) v else v[cells] }, numeric(n))
  m <- matrix(m, n); attr(m, "time") <- g$index$time[i]
  m
}

# Empty raster on the file's grid; its cell numbers match the order of the values
grib_raster <- function(g) {
  k <- g$grid; w <- function(x) ((x + 180) %% 360) - 180
  dx <- (w(k$lon2) - w(k$lon1)) / (k$ni - 1); dy <- (k$lat1 - k$lat2) / (k$nj - 1)
  terra::rast(nrows = k$nj, ncols = k$ni, xmin = w(k$lon1) - dx / 2, xmax = w(k$lon2) + dx / 2,
              ymin = k$lat2 - dy / 2, ymax = k$lat1 + dy / 2, crs = "EPSG:4326")
}
