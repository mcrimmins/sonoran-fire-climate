# Walkthrough 04: how does a day of rain turn into growth and then into dry fuel weather?
#
# Goes with: analyses/04_daily_climate_indices.qmd        Time: about 20 minutes        Optional: nothing waits on it
# Data: daily rain and temperature at ten long-running stations, from NOAA (public). Step 1 downloads them once, about 8 MB.
#       Nothing is needed from the other machines.
#
# Run it a line at a time with Ctrl+Enter. The outline button at the top right of the editor lists the steps.
# LOOK = what to notice. TRY = something to change. Stuck, or curious? Tell Claude the step number.

# Needs the packages here, config and yaml:   install.packages(c("here", "config", "yaml"))
source(here::here("R/download_ghcn_stations.R"))
source(here::here("R/daily_indices.R"))
s <- daily_settings()          # our thresholds, from config.yml daily_indices

# ---- 1. The data: one station ----

get_ghcn_stations()            # the first time takes about a minute
g <- read_ghcn_stations()
g$stations                     # the ten stations; one row each

here <- which(g$stations$name == "Phoenix Airport")
x <- data.frame(date = g$dates, rain = g$ppt[here, ], tmax = g$tmax[here, ], tmin = g$tmin[here, ])
head(x)                        # one row = one day; rain in mm, temperature in C
summary(x)

# A fire year runs October 1 to September 30 and is named for the year it ends in
x$fire_year <- fire_year(x$date)
in_year <- function(y) x[x$fire_year == y, ]

plot(rain ~ date, in_year(2005), type = "h", col = "#2a78d6", xlab = "", ylab = "Rain (mm)", main = "Phoenix, fire year 2005")
plot(rain ~ date, in_year(2002), type = "h", col = "#eb6834", xlab = "", ylab = "Rain (mm)", main = "Phoenix, fire year 2002")
# LOOK: fire year 2005 had the most desert acres burned on record, and 2002 was one of the driest.
#       When did the rain come in each? The two plots have different scales.

# ---- 2. What the air takes back ----

# With only temperature, evaporation demand is estimated from the day's warmth and its day-night range (Hargreaves)
x$demand <- hargreaves_pet(x$tmax, x$tmin, x$date, g$stations$lat[here])
plot(demand ~ date, in_year(2005), type = "l", col = "grey40", xlab = "", ylab = "mm per day", main = "Evaporation demand")
# LOOK: demand in June is several times that in December, so the same storm lasts far longer in winter.

# ---- 3. Soil wetness, by hand ----

# A bucket that holds s$soil_mm of water. Each day rain goes in, then the air takes some out. A full bucket loses
# water faster than a nearly empty one.
s$soil_mm
water <- 0
by_hand <- numeric(nrow(x))
for (day in seq_len(nrow(x))) {
  water <- min(water + x$rain[day], s$soil_mm)              # fill, and spill what doesn't fit
  water <- water * exp(-x$demand[day] / s$soil_mm)          # dry
  by_hand[day] <- water / s$soil_mm                         # as a share: 0 = empty, 1 = full
}

# The project's function does the same for every 4 km cell at once: rows are places, columns are days
x$wet <- soil_wetness(matrix(x$rain, 1), matrix(x$demand, 1))[1, ]
all.equal(by_hand, x$wet)      # should say TRUE

plot(wet ~ date, in_year(2005), type = "l", col = "#2a78d6", ylim = c(0, 1), xlab = "", ylab = "Soil wetness (0 to 1)")
lines(in_year(2005)$date, in_year(2002)$wet, col = "#eb6834")
abline(h = s$wet_ramp, lty = 3)
legend("topright", c("2005", "2002"), col = c("#2a78d6", "#eb6834"), lty = 1, bty = "n")
# LOOK: the dotted lines are where growth can start and where water no longer limits it.

# ---- 4. Growth days ----

# A day scores 0 to 1: wet enough soil times mild enough nights. Each part is a ramp between two settings.
s$wet_ramp
s$tmin_ramp
curve(ramp01(x, s$tmin_ramp[1], s$tmin_ramp[2]), -10, 15, xlab = "Night temperature (C)", ylab = "Score")

x$growth <- growth_days(x$wet, x$tmin)
total <- tapply(x$growth, x$fire_year, sum)
total[c("2002", "2005")]       # growth days in the whole fire year

full <- table(x$fire_year) >= 365
bar <- ifelse(names(total[full]) == "2005", "#2a78d6", ifelse(names(total[full]) == "2002", "#eb6834", "grey75"))
barplot(total[full], las = 2, cex.names = 0.7, border = NA, col = bar,
        ylab = "Growth days", main = "Phoenix, by fire year")
# LOOK: is 2005 the top year here? Growth days count weather that suits growth. They don't measure plants.

# ---- 5. Growth memory: last year's growth still counts ----

# Dead grass can stand for a year or more, so growth days are added up while older ones slowly fade
s$fade_days                    # after this many days, 37% of a growth day is left
x$memory <- growth_memory(matrix(x$growth, 1))[1, ]
x$memory[1:730] <- NA          # the first two years are still filling up
plot(memory ~ date, x, type = "l", col = "grey30", xlab = "", ylab = "Growth memory (days)")
abline(v = as.Date(c("2002-04-01", "2005-04-01")), col = c("#eb6834", "#2a78d6"))
# LOOK: where do the two fire seasons fall, on a peak, on the way down, or at the bottom?

# ---- 6. The drying clock: how long since the soil was wet ----

# Demand adds up on every day that the soil is dried out, and a soaking rain sets it back to zero
x$clock <- drying_clock(matrix(x$wet, 1), matrix(x$demand, 1))[1, ]
plot(clock ~ date, in_year(2005), type = "l", col = "#2a78d6", xlab = "", ylab = "Drying clock (mm)", ylim = range(x$clock[x$fire_year %in% c(2002, 2005)]))
lines(in_year(2005)$date, in_year(2002)$clock, col = "#eb6834")
legend("topleft", c("2005", "2002"), col = c("#2a78d6", "#eb6834"), lty = 1, bty = "n")

# Both years on June 1, side by side
june <- x[x$date %in% as.Date(c("2002-06-01", "2005-06-01")), c("date", "memory", "clock")]
june
# LOOK: 2002 was drier but had little growth behind it. 2005 had less drying and more than twice the growth memory.
#       Growth and drying are separate questions, and the idea we are testing is that a big
#       desert fire year needs both.

# ---- 7. Change something ----

# TRY: a soil that holds half or twice as much water. Does the ranking of the years change?
s2 <- s
s2$soil_mm <- 25
wet2 <- soil_wetness(matrix(x$rain, 1), matrix(x$demand, 1), capacity = s2$soil_mm)[1, ]
total2 <- tapply(growth_days(wet2, x$tmin, s2), x$fire_year, sum)
cor(total[full], total2[full], method = "spearman")      # 1 = the same ranking
plot(as.vector(total[full]), as.vector(total2[full]), pch = 19, col = "grey50", xlab = "Growth days, our setting", ylab = "Growth days, changed setting")

# TRY: another station. Change "Phoenix Airport" in step 1 and run steps 1 to 6 again. At Tucson Airport, 16 mm of rain
#      in late May 2005 set the drying clock back to zero just before June. At Blythe Airport, 2005 is the top growth year.
# TRY: other years. Replace 2002 and 2005 with any two from 1983 on.

# ---- 8. What this leaves out ----

# - One station is not the desert. The page averages ten, and the maps use every 4 km cell.
# - The thresholds are starting guesses (docs/working_choices.md). Step 7 is how to see whether one matters.
# - Two years picked because we know how they ended prove nothing. The test against all years is in analyses/05.
#
# Next: open analyses/04_daily_climate_indices.qmd and find these same curves, or ask Claude about any step.
