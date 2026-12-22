# What can our Synoptic account reach? Asks for one day of data at several ages.
# Needs SYNOPTIC_TOKEN in ~/.Renviron (the token, not the API key). Never prints the token.
library(curl); library(jsonlite)

token <- Sys.getenv("SYNOPTIC_TOKEN")
if (!nzchar(token)) stop("SYNOPTIC_TOKEN not found. Add it to ~/.Renviron and restart R.")

stations <- c("KPHX", "AZM01", "MAHB")   # airport, AZMet Tucson, Maricopa Flood Control
days <- c(Sys.Date() - 7, Sys.Date() - 330,
          as.Date(c("2024-06-15", "2020-06-15", "2015-06-15", "2005-06-15", "2000-06-15")))

check_one <- function(stid, day) {
  url <- paste0("https://api.synopticdata.com/v2/stations/timeseries?stid=", stid,
                "&start=", format(day, "%Y%m%d0000"), "&end=", format(day, "%Y%m%d2359"),
                "&vars=wind_speed&token=", curl_escape(token))
  out <- data.frame(station = stid, day = format(day), http = NA_integer_, n_times = 0L,
                    n_wind = 0L, minutes_between = NA_real_, message = "")
  r <- tryCatch(curl_fetch_memory(url), error = function(e) NULL)
  if (is.null(r)) { out$message <- "connection failed"; return(out) }
  out$http <- r$status_code
  x <- tryCatch(fromJSON(rawToChar(r$content), simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(x)) { out$message <- "reply was not JSON"; return(out) }
  msg <- x$SUMMARY$RESPONSE_MESSAGE
  if (!is.null(msg)) out$message <- gsub(token, "<token>", msg, fixed = TRUE)
  if (length(x$STATION)) {
    o <- x$STATION[[1]]$OBSERVATIONS
    out$n_times <- length(o$date_time)
    out$n_wind <- sum(!vapply(o$wind_speed_set_1, is.null, logical(1)))
    if (out$n_times > 1) {
      t <- as.POSIXct(unlist(o$date_time), format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
      out$minutes_between <- round(median(as.numeric(diff(t), units = "mins")), 1)
    }
  }
  out
}

res <- list()
for (s in stations) for (i in seq_along(days)) {
  res[[length(res) + 1]] <- check_one(s, days[i])
  Sys.sleep(1)
}
print(do.call(rbind, res), row.names = FALSE, right = FALSE)
