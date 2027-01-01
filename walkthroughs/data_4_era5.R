# Walkthrough, data 4: what was the weather doing hour by hour, and how much of it can we believe?
#
# Goes with: catalog/era5.qmd        Time: about 35 minutes        Optional: nothing waits on it
# Data: every hour of June 2020 and July 2021 where the Bush Fire started and at Phoenix Airport, as stored in the ERA5 files,
#       plus daily values for the study area since 1979. Step 1 downloads one file of a few MB, once.
#
# Run it a line at a time with Ctrl+Enter. The outline button at the top right of the editor lists the steps.
# LOOK = what to notice. TRY = something to change. Stuck, or curious? Tell Claude the step number.

# Needs the packages here, config and yaml:   install.packages(c("here", "config", "yaml"))
source(here::here("R/walkthrough_data.R"))
blue <- "#2a78d6"; orange <- "#eb6834"

# ---- 1. The data: one row is one place at one hour ----

d <- walkthrough_data("era5")
hours <- d$hourly                       # ERA5-Land, a grid of about 9 km
head(hours)
# ERA5 is a weather model run over the past and pulled toward observations. It has a value for every hour and place,
# also where nobody measured. Stored as: t2m air temperature, d2m dew point and skt ground surface temperature (kelvin),
# u10 and v10 the two parts of the wind (m/s), sm1 top soil moisture, tp rain (m), ssrd sunshine (J per square meter).

# ---- 2. Make it readable ----

# Hours are in UTC. Arizona is 7 hours behind, all year
hours$local <- hours$time_utc - 7 * 3600                  # R still prints "UTC" after it; read it as Arizona time
hours$date <- as.Date(format(hours$local, "%Y-%m-%d")); hours$hour <- as.integer(format(hours$local, "%H"))
hours$temp <- hours$t2m - 273.15
hours$dewpoint <- hours$d2m - 273.15

# Relative humidity and VPD aren't stored. They follow from temperature and dew point
holds <- function(temp) 0.6108 * exp(17.27 * temp / (temp + 237.3))       # the most vapor air can hold, in kPa
hours$rh <- pmin(100, 100 * holds(hours$dewpoint) / holds(hours$temp))
hours$vpd <- pmax(0, holds(hours$temp) - holds(hours$dewpoint))

# Wind: u blows toward the east, v toward the north. Speed is the length of the arrow; direction is where it comes from
hours$wind <- sqrt(hours$u10^2 + hours$v10^2)
hours$from <- (atan2(-hours$u10, -hours$v10) * 180 / pi) %% 360                 # 270 = from the west
hours[hours$place == "Bush Fire" & hours$date == as.Date("2020-06-14") & hours$hour %in% 12:18, c("local", "temp", "rh", "vpd", "wind", "from")]

# ---- 3. Rain and sun are running totals ----

x <- hours[hours$place == "Bush Fire" & hours$time_utc < as.POSIXct("2020-07-10", tz = "UTC"), ]
plot(x$local[1:96], x$ssrd[1:96] / 1e6, type = "o", pch = 16, cex = 0.5, col = blue, xlab = "Arizona time", ylab = "Stored value (MJ per square meter)")
# LOOK: the sun can't shine through the night at full strength. Each value is the total since 00 UTC, which is 5 pm in Arizona.

# The amount in one hour is the value minus the one before, except at 01 UTC, where the total has just started again.
# An amount belongs to the hour that ENDS at its time
per_hour <- function(total, utc) {
  out <- c(NA, diff(total)); start <- format(utc, "%H") == "01"; out[start] <- total[start]; pmax(out, 0)
}
sun <- per_hour(x$ssrd, x$time_utc) / 1e6
plot(x$local[1:96], sun[1:96], type = "h", lwd = 3, lend = 1, col = "#eda100", xlab = "Arizona time", ylab = "Sunshine in the hour (MJ per square meter)")
# LOOK: now it rises and sets. Forgetting this step would turn a few storms into rain all day.

# ---- 4. Hours into days: does our work match the project's? ----

by_hand <- function(place) {
  h <- hours[hours$place == place, ]
  h$rain <- c(per_hour(h$tp, h$time_utc)[-1], NA) * 1000                        # an hour's amount is stored at its end, so move it back one row
  h <- h[ave(h$hour, h$date, FUN = length) == 24, ]                             # whole days only
  day <- function(v, fun) as.vector(tapply(v, h$date, fun))
  data.frame(region = place, date = unique(h$date), tmax = day(h$temp, max), rhmin = day(h$rh, min), vpdmax = day(h$vpd, max),
             windmax = day(h$wind, max), ppt = day(h$rain, sum))
}
mine <- rbind(by_hand("Bush Fire"), by_hand("Phoenix Airport"))
both <- merge(mine, d$project, by = c("region", "date"), suffixes = c("", "_project"))
nrow(both)                              # 61 days at 2 places = 122
vapply(c("tmax", "rhmin", "vpdmax", "windmax", "ppt"), function(v) max(abs(both[[v]] - both[[paste0(v, "_project")]])), 0)
# LOOK: the largest differences should be tiny (rounding). That is R/build_era5_summary.R, checked by hand.

# ---- 5. The day has a shape ----

june <- x[format(x$local, "%Y-%m") == "2020-06", ]
shape <- aggregate(cbind(temp, rh, vpd, wind) ~ hour, june, mean)
par(mfrow = c(2, 2), mar = c(4, 4, 1, 1))
plot(shape$hour, shape$temp, type = "l", lwd = 2, col = orange, xlab = "Hour", ylab = "Temperature (deg C)")
plot(shape$hour, shape$rh, type = "l", lwd = 2, col = blue, xlab = "Hour", ylab = "Relative humidity (%)")
plot(shape$hour, shape$vpd, type = "l", lwd = 2, col = orange, xlab = "Hour", ylab = "VPD (kPa)")
plot(shape$hour, shape$wind, type = "l", lwd = 2, col = "grey40", xlab = "Hour", ylab = "Wind (m/s)")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# LOOK: do the hottest, driest and windiest hours come together? A daily mean hides the few hours when they do.

# ---- 6. The Bush Fire, hour by hour ----

fire <- x[x$date >= as.Date("2020-06-12") & x$date <= as.Date("2020-06-20"), ]
reports <- d$bush; reports$time <- as.POSIXct(reports$report_time, tz = "UTC")     # treated as Arizona time, like local above
par(mfrow = c(3, 1), mar = c(2, 4, 1, 1))
plot(fire$local, fire$vpd, type = "l", lwd = 2, col = orange, xlab = "", ylab = "VPD (kPa)")
plot(fire$local, fire$wind, type = "l", lwd = 2, col = "grey40", xlab = "", ylab = "Wind (m/s)")
plot(reports$time, reports$acres / 1000, type = "b", pch = 16, xlim = range(fire$local), xlab = "", ylab = "Thousand acres")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# LOOK: the fire started on June 13 and added 46,800 acres between the reports of June 14 and June 15. Do the wind and dryness of those
#       hours stand out from the days around them, or was this an ordinary June? Compare one grid cell with a fire that soon covered many.

# ---- 7. The air above: mixing, gusts and instability ----

up <- d$upper; up$local <- up$time_utc - 7 * 3600          # ERA5, a coarser grid of about 28 km
up$hour <- as.integer(format(up$local, "%H")); up$month <- format(up$local, "%Y-%m")
up <- up[up$place == "Bush Fire" & up$month %in% c("2020-06", "2021-07"), ]
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (v in c("blh", "fg10", "cape")) {
  m <- tapply(up[[v]], list(up$hour, up$month), mean)
  matplot(0:23, m, type = "l", lwd = 2, lty = 1, col = c(orange, blue), ylim = c(0, max(m)), xlab = "Hour", ylab = "",
          main = c(blh = "Mixing height (m)", fg10 = "Gust (m/s)", cape = "CAPE (J/kg)")[[v]])
}
legend("topleft", c("June 2020", "July 2021"), col = c(orange, blue), lwd = 2, bty = "n")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# Mixing height is how deep the air is stirred: deep mixing brings strong winds down and lifts smoke. CAPE is fuel for thunderstorms.
# LOOK: how does a dry June afternoon differ from a wet July one? Which would carry a grass fire, and which would start one?

# ---- 8. How good is the wind? ----

w <- d$wind_hours                       # our check against 45 fire weather stations (RAWS), 2005-2025. NULL if it wasn't on the ThinkCentre
s <- w[w$season == "foresummer", ]
plot(s$hour, s$obs, type = "l", lwd = 2, ylim = c(0, max(s$obs)), xlab = "Hour", ylab = "Mean wind, April to June (m/s)")
lines(s$hour, s$era5, lwd = 2, col = orange); legend("bottomright", c("Stations", "ERA5-Land"), col = c("black", orange), lwd = 2, bty = "n")
round(c(mean_gap = mean(s$era5 - s$obs), gap_at_windiest_hour = (s$era5 - s$obs)[which.max(s$obs)]), 1)
# LOOK: ERA5-Land is too calm, most of all when it matters. But it follows which days and months are windy. So use it for when the
#       wind rose and how unusual that was, and use stations for how fast it blew. "Wind over 9 m/s" will almost never come up here.
mean(hours$wind > 9)

# ---- 9. Was it unusual? Forty-seven years of days ----

area <- d$area                          # study area average, one row a day since 1979
area$year <- as.integer(format(area$date, "%Y")); area$md <- format(area$date, "%m-%d")
june_days <- area[area$md >= "06-01" & area$md <= "06-30", ]
percentile <- function(v) 100 * rank(v) / length(v)
june_days$vpd_pct <- percentile(june_days$vpdmax); june_days$wind_pct <- percentile(june_days$windmax)
june_days[june_days$date >= as.Date("2020-06-12") & june_days$date <= as.Date("2020-06-18"), c("date", "tmax", "rhmin", "vpdmax", "windmax", "vpd_pct", "wind_pct")]
# A percentile compares ERA5 with itself, so the calm bias mostly drops out. 90 = higher than 90% of June days.
# LOOK: were these days extreme, or just June?

plot(june_days$vpdmax, june_days$windmax, pch = 16, cex = 0.4, col = "grey75", xlab = "Highest VPD of the day (kPa)", ylab = "Highest hourly wind (m/s)", main = "June days since 1979")
b <- june_days[june_days$date %in% as.Date(c("2020-06-13", "2020-06-14", "2020-06-15")), ]
points(b$vpdmax, b$windmax, pch = 16, col = orange); text(b$vpdmax, b$windmax, format(b$date, "%d"), pos = 3, col = orange)
mean(june_days$vpd_pct > 90 & june_days$wind_pct > 90) * 100                 # percent of June days that were both
# LOOK: if dryness and wind had nothing to do with each other, 1% of days would be in the top tenth of both. Is it more or less?

# ---- 10. Change something ----

# TRY: count the hours that were hot, dry and windy together at the Bush Fire in June 2020. Change the limits and see how fast it changes.
hot <- 35; dry <- 10; windy <- 4
both_hours <- june$temp >= hot & june$rh <= dry & june$wind >= windy
sum(both_hours); tapply(both_hours, june$date, sum)
runs <- rle(both_hours); max(c(0, runs$lengths[runs$values]))                # the longest spell, in hours
# LOOK: this count, for every place and day since 1979, is the next ERA5 job. Which limits would you want it to use, and why?

# TRY: set place to "Phoenix Airport" where step 3 says "Bush Fire", and run steps 3 and 5 again. How does the city cell differ?

# ---- 11. What this leaves out ----

# - A 9 km cell averages over ridges, canyons and city. It doesn't see the wind in one canyon.
# - Rain over the whole area and a month or more is close to PRISM's. Single storms at one place haven't been tested.
# - Stored potential evaporation has some impossible hours, so it isn't used here.
# - Hours since 1979 make patterns easy to find by chance. Decide what to look for before counting.
