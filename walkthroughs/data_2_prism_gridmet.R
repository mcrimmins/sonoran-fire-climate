# Walkthrough, data 2: what do PRISM and gridMET say about a day, a month and a year, and when can we trust them?
#
# Goes with: catalog/prism.qmd, catalog/gridmet.qmd        Time: about 35 minutes        Optional: nothing waits on it
# Data: every day 1981-2025 at the grid cells of four long-running stations, with what the stations measured themselves,
#       plus rain maps of two storms. Step 1 downloads one file of a few MB, once.
#
# Run it a line at a time with Ctrl+Enter. The outline button at the top right of the editor lists the steps.
# LOOK = what to notice. TRY = something to change. Stuck, or curious? Tell Claude the step number.

# Needs the packages here, config and yaml:   install.packages(c("here", "config", "yaml"))
source(here::here("R/walkthrough_data.R"))
source(here::here("R/seasons.R"))
blue <- "#2a78d6"; orange <- "#eb6834"

# ---- 1. The data: one row is one place on one day ----

d <- walkthrough_data("prism_gridmet")
daily <- d$daily
d$places                                # three airports and Organ Pipe Cactus National Monument
head(daily)
# Rain is in mm and temperature in deg C. Both products fill a grid of about 4 km from stations and terrain.
# "Study area" is the average of all its cells, for rain only, so its other columns are empty.

place <- "Tucson Airport"
x <- daily[daily$place == place, ]
summary(x[c("prism_rain", "gridmet_rain", "station_rain", "prism_tmax", "gridmet_tmax", "station_tmax")])
# LOOK: the grids have no gaps, and the station may. A grid always gives a number, even where nothing was measured.

# ---- 2. One monsoon, seen three ways ----

s <- x[x$date >= as.Date("2021-07-01") & x$date <= as.Date("2021-08-31"), ]
top <- max(s$prism_rain, s$gridmet_rain, s$station_rain, na.rm = TRUE)
plot(s$date, s$station_rain, type = "h", lwd = 6, lend = 1, col = "grey75", ylim = c(0, top), xlab = "", ylab = "Rain (mm)", main = paste(place, "2021"))
lines(s$date, s$prism_rain, type = "o", pch = 16, cex = 0.6, col = blue)
lines(s$date, s$gridmet_rain, type = "o", pch = 16, cex = 0.6, col = orange)
legend("topright", c("Station", "PRISM", "gridMET"), col = c("grey75", blue, orange), lwd = c(6, 1, 1), bty = "n")
# LOOK: do the three agree on which days it rained? Is PRISM sometimes a day behind the others?

# ---- 3. When does a day start? ----

# PRISM's July 15 runs from 5 am on July 14 to 5 am on July 15. gridMET and the airports run midnight to midnight.
# So the afternoon high that PRISM files under July 15 happened on July 14. Test it: compare PRISM with the station
# on the same date, then with the station one day earlier.
before <- function(v, n = 1) c(rep(NA, n), head(v, -n))        # each day's value from n days earlier
summer <- as.integer(format(x$date, "%m")) %in% 7:9
r <- function(a, b) round(cor(a[summer], b[summer], use = "complete.obs"), 2)
c(same_day = r(x$prism_tmax, x$station_tmax), day_before = r(x$prism_tmax, before(x$station_tmax)))
c(same_day = r(x$gridmet_tmax, x$station_tmax), day_before = r(x$gridmet_tmax, before(x$station_tmax)))
c(same_day = r(x$prism_rain, x$station_rain), day_before = r(x$prism_rain, before(x$station_rain)))
# LOOK: PRISM's high temperature matches the station a day earlier. Its rain is split between the two days,
#       because monsoon storms can run past midnight, and rain after midnight is on the same date in both.

# TRY: set place to "Organ Pipe Cactus" in step 1 and come back. Its observer reads the gauge in the morning, so its rain
#      is dated much like PRISM's. Then set it back. Two records can both be right and still be a day apart.

# ---- 4. What does a day's error do to a month or a season? ----

# Correlation between each grid and the station, for totals over longer and longer periods
agreement <- function(period) {
  t <- aggregate(cbind(prism_rain, gridmet_rain, station_rain) ~ period, data.frame(x, period), sum)
  round(cor(t$station_rain, t[c("prism_rain", "gridmet_rain")]), 2)[1, ]
}
rbind(day = agreement(x$date),
      week = agreement(as.integer(x$date) %/% 7),
      month = agreement(format(x$date, "%Y-%m")),
      fire_year = agreement(fire_year(x$date)))
# LOOK: how fast does it improve? Days are the hardest. This is why our daily work with fires uses several days at a time.
# Careful: PRISM probably used this very station, so this is the best case. Where there is no station, expect worse.

# ---- 5. A winter storm and a monsoon storm ----

show_rain <- function(m, title) {
  breaks <- c(0, 1, 5, 10, 20, 40, 80, 500)
  image(m$lon, m$lat, m$rain, breaks = breaks, col = c("grey92", hcl.colors(6, "Blues", rev = TRUE)), asp = 1 / cos(33.3 * pi / 180),
        xlim = range(d$study_area$lon, na.rm = TRUE), ylim = range(d$study_area$lat, na.rm = TRUE), xlab = "", ylab = "", main = title, cex.main = 0.95)
  lines(d$study_area$lon, d$study_area$lat, col = "grey40")
  wet <- m$rain[!is.na(m$rain)]
  mtext(sprintf("%.0f%% of cells had 1 mm or more, wettest cell %.0f mm", 100 * mean(wet >= 1), max(wet)), cex = 0.8)
}
d$storm_days                            # PRISM's dates. The gridMET maps are of the day before, to cover nearly the same hours
par(mfrow = c(2, 2), mar = c(2, 2, 3, 1))
show_rain(d$storms$winter$prism, "PRISM, winter storm");   show_rain(d$storms$winter$gridmet, "gridMET, winter storm")
show_rain(d$storms$monsoon$prism, "PRISM, monsoon storms"); show_rain(d$storms$monsoon$gridmet, "gridMET, monsoon storms")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# Colours: grey is under 1 mm, then steps at 5, 10, 20, 40 and 80 mm.
# LOOK: the winter storm wets nearly everything. The monsoon storms leave most of the desert dry. A station in the wrong
#       spot misses them, and then so does a grid built from stations. In which season would you trust one cell on one day?

# ---- 6. Dry air: two numbers called VPD ----

# Vapor pressure deficit is how much more moisture the air could hold. By hand, from the day's high and the dew point:
holds <- function(temp) 6.1078 * exp(17.269 * temp / (temp + 237.3))      # the most vapor air can hold, in hPa
by_hand <- holds(x$prism_tmax) - holds(x$prism_dewpoint)
summary(by_hand - x$prism_vpdmax)
plot(x$prism_vpdmax, by_hand, pch = ".", col = blue, xlab = "PRISM's VPDmax (hPa)", ylab = "By hand (hPa)"); abline(0, 1)
# LOOK: close to the line, but not on it, because PRISM maps VPD from stations by itself instead of computing it this way.
#       VPDmax is the driest moment of the day, set mostly by the high temperature.

month <- as.integer(format(x$date, "%m"))
vpd <- aggregate(cbind(prism_max = prism_vpdmax / 10, gridmet_mean = gridmet_vpd) ~ month, x, mean)      # 10 hPa = 1 kPa
matplot(vpd$month, vpd[-1], type = "o", pch = 16, lty = 1, col = c(blue, orange), ylim = c(0, max(vpd[-1])), xlab = "Month", ylab = "VPD (kPa)")
legend("topleft", c("PRISM, the day's highest", "gridMET, the day's mean"), col = c(blue, orange), lwd = 1, pch = 16, bty = "n")
# LOOK: same name, different units and a different part of the day. A threshold found with one can't be used with the other.

# ---- 7. A normal year, and a big fire year ----

area <- daily[daily$place == "Study area", ]
area$season <- season_of(area$date)     # foresummer Apr-Jun, monsoon Jul-Sep, cool Oct-Mar (seasons.yml)
area$fire_year <- fire_year(area$date)  # October to September, named for the year it ends in
area <- area[area$fire_year %in% 1982:2025, ]                     # whole fire years only

by_season <- tapply(area$prism_rain, list(area$fire_year, area$season), sum)
round(colMeans(by_season))              # mm in a normal year, by season
barplot(t(by_season[, c("cool", "foresummer", "monsoon")]), las = 2, cex.names = 0.7, border = NA, col = c(blue, "#eda100", orange),
        legend.text = TRUE, args.legend = list(x = "topright", bty = "n", horiz = TRUE), ylab = "Rain over the study area (mm)")
by_season["2005", ]
rank(-by_season[, "cool"])["2005"]      # 1 = the wettest cool season of 44
# LOOK: fire year 2005 burned more than any other in step 7 of the fire records walkthrough. Which season's rain was unusual?
#       The rain came first, grew the grass, and the fires came months later.

# Do PRISM and gridMET agree on which fire years were wet?
g <- tapply(area$gridmet_rain, area$fire_year, sum); p <- rowSums(by_season)
plot(p, g, pch = 16, col = "grey50", xlab = "PRISM (mm in a fire year)", ylab = "gridMET (mm in a fire year)"); abline(0, 1)
text(p["2005"], g["2005"], "2005", pos = 2, col = orange)
round(c(correlation = cor(p, g), gridmet_minus_prism_mm = mean(g - p)), 2)

# ---- 8. What only gridMET has: fuel dryness and wind ----

erc <- tapply(x$gridmet_erc, format(x$date, "%j"), quantile, c(0.1, 0.5, 0.9), na.rm = TRUE)
erc <- do.call(rbind, erc)[1:365, ]
matplot(erc, type = "l", lty = 1, col = c("grey70", "black", "grey70"), xlab = "Day of the year", ylab = "ERC", main = paste(place, "1981-2025"))
y2021 <- x[format(x$date, "%Y") == "2021", ]
lines(as.integer(format(y2021$date, "%j")), y2021$gridmet_erc, col = orange)
# ERC (energy release component) rises as large dead fuels dry out. Black is a normal day, grey the lowest and highest
# tenth, orange 2021.
# LOOK: ERC peaks in the hot dry weeks before the monsoon and drops when rain arrives. It is computed for a conifer
#       forest (fuel model G), so read it as "how dry for the time of year", never as the state of desert grass.

boxplot(gridmet_wind ~ month, x, outline = FALSE, border = "grey50", col = "grey92", xlab = "Month", ylab = "gridMET wind (m/s)")
# Careful: gridMET's wind comes from a 32 km model. Against 45 fire weather stations it followed the windier and calmer
# months poorly, worst of all in the monsoon (catalog/era5.qmd). Use ERA5-Land or the stations for wind.

# ---- 9. Change something ----

# TRY: another place. Set place in step 1 to "Phoenix Airport" or "Blythe Airport" and run steps 2 to 4 again.

# TRY: what counts as a wet day? Change the 1 mm and see how the grids and the station part ways.
wet_mm <- 1
colMeans(x[c("prism_rain", "gridmet_rain", "station_rain")] >= wet_mm, na.rm = TRUE) * 365      # wet days a year
# LOOK: try 0.1 and 10. Grids tend to spread rain out: more days with a little, fewer with a lot.

# ---- 10. What this leaves out ----

# - Four cells at long-running stations are the easy places. Most of the desert is far from a gauge.
# - Stations move and change instruments, so neither product should carry a claim about long-term trends on its own.
# - PRISM has no wind, and neither has hours. For the hour a fire took off, see walkthroughs/data_4_era5.R.
# - Weather dries the fuel, but it has to grow first. That is the next walkthrough: walkthroughs/data_3_fuels.R.
