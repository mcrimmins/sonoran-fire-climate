# Walkthrough, data 1: what do our fire records hold, and how far can we trust them?
#
# Goes with: catalog/fpa_fod.qmd, mtbs.qmd, ics209.qmd, fired.qmd        Time: about 30 minutes        Optional: nothing waits on it
# Data: every recorded fire that started in the study area 1992-2024 (FPA FOD), every large fire that touched it since 1984
#       (MTBS), and the daily growth of those large fires (ICS-209, FIRED). Step 1 downloads one file of a few MB, once.
#
# Run it a line at a time with Ctrl+Enter. The outline button at the top right of the editor lists the steps.
# LOOK = what to notice. TRY = something to change. Stuck, or curious? Tell Claude the step number.

# Needs the packages here, config and yaml:   install.packages(c("here", "config", "yaml"))
source(here::here("R/walkthrough_data.R"))
blue <- "#2a78d6"; orange <- "#eb6834"

# ---- 1. The data: one row is one reported fire ----

d <- walkthrough_data("fire_records")
fires <- d$fires               # FPA FOD: fires of every size, from federal, state and local reports
nrow(fires)
head(fires)
summary(fires[c("discovered", "acres")])
# LOOK: compare the median size with the mean. What does the gap between them say?

# ---- 2. Most fires are tiny, and a few burn nearly everything ----

size <- cut(fires$acres, c(0, 0.25, 10, 100, 1000, 10000, Inf), c("to 0.25", "to 10", "to 100", "to 1,000", "to 10,000", "over 10,000"))
share <- rbind(fires = prop.table(table(size)), acres = prop.table(tapply(fires$acres, size, sum, default = 0)))
round(100 * share, 1)          # percent of fires and of acres in each size class
barplot(share, beside = TRUE, col = c("grey75", orange), border = NA, legend.text = TRUE, args.legend = list(x = "top", bty = "n"),
        xlab = "Acres", ylab = "Share of the total")

# The same idea in one number: what share of all acres came from the 100 largest fires?
largest <- sort(fires$acres, decreasing = TRUE)
sum(largest[1:100]) / sum(largest)
# LOOK: about 7 in 10 records are fires of a quarter acre or less. Counting fires and adding up acres answer different questions:
#       counts tell you about ignitions and reporting, acres about a few extreme events.

# ---- 3. Is the record the same from year to year? ----

fires$year <- as.integer(format(fires$discovered, "%Y"))
per_year <- table(fires$year)
barplot(per_year, las = 2, cex.names = 0.7, border = NA, col = ifelse(names(per_year) == "2018", orange, "grey75"), ylab = "Fires reported")
# LOOK: 2018 has several times as many fires as the years around it. Did the desert really have that many more?

big_enough <- fires[fires$acres >= 100, ]
barplot(table(factor(big_enough$year, 1992:2024)), las = 2, cex.names = 0.7, border = NA, col = "grey75", ylab = "Fires of 100 acres or more")
# LOOK: does 2018 still stand out among fires of 100 acres or more?

# Who sent in the reports? Compare 2018 with the years on either side
near <- fires[fires$year %in% 2016:2020, ]
table(near$agency, near$year)          # ST/C&L = state, county and local
table(near$system, near$year)          # the database each record came from
head(sort(table(fires$reported_by[fires$year == 2018]), decreasing = TRUE), 10)
# LOOK: is the jump spread over everyone, or does it come from one place? We haven't traced it yet, so tell Claude what you find.

# ---- 4. What starts them? ----

cause <- table(fires$cause, fires$year)
barplot(cause, las = 2, cex.names = 0.7, border = NA, col = c(Human = blue, Lightning = "#eda100", Unknown = "grey75")[rownames(cause)],
        legend.text = TRUE, args.legend = list(x = "topleft", bty = "n"), ylab = "Fires reported")
# LOOK: from 2010 most fires in many years have no cause on record. That is the reporting, not the desert, so a trend in
#       human or lightning fires across 2010 can't be read straight from this table.

# Does a better record of cause come with size?
round(prop.table(table(fires$cause, fires$acres >= 100), 2), 2)        # TRUE = 100 acres or more

month <- factor(format(fires$discovered, "%m"), sprintf("%02d", 1:12), month.abb)
barplot(table(fires$cause, month)[c("Human", "Lightning"), ], beside = TRUE, border = NA, col = c(blue, "#eda100"),
        legend.text = TRUE, args.legend = list(x = "topright", bty = "n"), ylab = "Fires")
# LOOK: human fires peak in May and June, before the monsoon. Lightning fires peak with it, in July and August.

# ---- 5. Where, and how exactly? ----

plot(d$study_area$lon, d$study_area$lat, type = "l", asp = 1 / cos(33.3 * pi / 180), xlab = "", ylab = "", main = "Where fires started")
points(fires$lon, fires$lat, pch = ".", col = blue)
points(lat ~ lon, big_enough, pch = 1, cex = 0.4 + sqrt(big_enough$acres) / 100, col = orange)
# LOOK: the dots draw the cities and highways. Do the large fires (circles) follow the same pattern?

# A closer look around Phoenix
zoom <- fires[fires$lon > -112.3 & fires$lon < -111.9 & fires$lat > 33.6 & fires$lat < 33.9, ]
plot(lat ~ lon, zoom, pch = 19, cex = 0.3, asp = 1 / cos(33.7 * pi / 180), xlab = "", ylab = "", main = "North Phoenix")
# LOOK: any rows, grids or piles of dots? Locations are only good to about a square mile (one survey section).
mean(duplicated(fires[c("lon", "lat")]))      # share of fires sitting exactly on top of another one
# So never read one fire's slope, vegetation or distance to a road from its dot. Use many fires together.

# ---- 6. Fire years ----

# Our fire year runs October 1 to September 30 and is named for the year it ends in. By hand, then with the project's function:
by_hand <- fires$year + (as.integer(format(fires$discovered, "%m")) >= 10)
fires$fire_year <- fire_year(fires$discovered)
all(by_hand == fires$fire_year)        # should say TRUE

acres <- tapply(fires$acres, factor(fires$fire_year, 1992:2024), sum, default = 0)
barplot(acres / 1000, las = 2, cex.names = 0.7, border = NA, col = ifelse(names(acres) %in% c("2005", "2020"), orange, "grey75"),
        ylab = "Thousand acres", main = "Acres of fires that started in the study area")
# LOOK: 2005 and 2020 stand alone. With two years like that in 33, anything we say about "big years" rests on very few cases.

# ---- 7. The large fires as shapes, and the desert's edge ----

large <- d$large               # MTBS: fires of 1,000 acres or more, mapped from satellite, whole even where they leave the desert
large <- large[large$incid_type == "Wildfire", ]
nrow(large)
draw_fire <- function(id, title) {
  s <- d$shapes[[id]]
  plot(s, type = "n", asp = 1 / cos(33.5 * pi / 180), xlab = "", ylab = "", main = title)
  polygon(s$lon, s$lat, col = "#eb683466", border = orange)
  lines(d$study_area, lwd = 2)
}
bush <- large[toupper(large$fire_name) == "BUSH" & format(large$ig_date, "%Y") == "2020", ]
draw_fire(bush$event_id, "Bush Fire, June 2020 (black line = edge of the study area)")
bush[c("acres", "acres_in_exploratory")]
# LOOK: about a third of the Bush Fire burned inside the desert boundary. The rest was uphill.

# Is a fire a desert fire? By hand: what share of its acres lies inside?
inside <- large$acres_in_exploratory / large$acres
hist(inside, breaks = 20, col = "grey75", border = "white", xlab = "Share of the fire inside the study area", main = "")
by_hand <- ifelse(inside >= 0.95, "desert", ifelse(inside >= 0.05, "crossing", "edge"))
table(by_hand, project = large$edge_group)    # the project's own labels: everything should fall on matching names

c(whole_fires = sum(large$acres), inside_only = sum(large$acres_in_exploratory))
# LOOK: only about 30% of the acres of these fires burned inside. Totals of whole fires would mostly describe the mountains.

# ---- 8. The same fire in two records ----

both <- merge(large, fires[c("mtbs_id", "discovered", "acres", "name")], by.x = "event_id", by.y = "mtbs_id", suffixes = c("_mtbs", "_fod"))
plot(acres_fod ~ acres_mtbs, both, log = "xy", pch = 19, col = "#2a78d688", xlab = "Acres, MTBS map", ylab = "Acres, FPA FOD report")
abline(0, 1)
both$days_apart <- as.numeric(both$ig_date - both$discovered)
table(abs(both$days_apart) <= 1)
both[abs(both$days_apart) > 30, c("fire_name", "ig_date", "discovered", "acres_mtbs", "acres_fod")]
# LOOK: the King Valley Fire is dated January 1 in MTBS and early October in FPA FOD. That would move it from fire year 2006
#       into 2005, and from the cool season's start to its middle.
#       When the two are more than 30 days apart, the project uses the FPA FOD date.

# ---- 9. One fire, day by day ----

# Crews filed a status report most evenings (ICS-209). FIRED sees the burned ground from space (MODIS).
reports <- d$reports[d$reports$event_id == bush$event_id, ]
reports$time <- as.POSIXct(reports$report_time, tz = "America/Phoenix")
days <- d$days[d$days$event_id == bush$event_id, ]
days$time <- as.POSIXct(paste(days$date, "23:59"), tz = "America/Phoenix")

plot(acres / 1000 ~ time, reports, type = "b", pch = 19, col = blue, xlim = range(reports$time[1:14], days$time[days$date < "2020-06-28"]),
     ylim = c(0, bush$acres / 1000), xlab = "June 2020", ylab = "Thousand acres", main = "Bush Fire")
lines(total_acres / 1000 ~ time, days, type = "s", col = orange, lwd = 2)
abline(h = bush$acres / 1000, lty = 3)
legend("bottomright", c("Status reports", "Satellite (FIRED)", "Final map (MTBS)"), col = c(blue, orange, "black"), lty = c(1, 1, 3), bty = "n")

# How much did it grow between reports?
growth <- diff(c(0, reports$acres))
all.equal(growth, as.numeric(reports$growth_ac))       # the project's own column; should say TRUE
data.frame(report = reports$report_time, acres = reports$acres, growth, people = reports$personnel)
# LOOK: the report of June 15 adds 46,800 acres. That growth happened between two reports, on the evening of June 14 or on June 15, so it
#       can't be tied to one hour's wind without help from another record. FIRED dates can also run a day or more late.

# ---- 10. Change something ----

# TRY: another fire. List the largest with daily records, and put an event_id into steps 7 and 9 in place of bush$event_id.
tracked <- large[large$event_id %in% d$reports$event_id & large$event_id %in% d$days$event_id, ]
head(tracked[order(-tracked$acres_in_exploratory), c("event_id", "fire_name", "ig_date", "acres", "acres_in_exploratory")], 10)

# TRY: where should "a fire that matters" start? Change the 100 acres and see whether the yearly ranking holds.
cut_ac <- 100
count_at <- function(ac) table(factor(fires$fire_year[fires$acres >= ac], 1992:2024))
cor(as.vector(count_at(cut_ac)), as.vector(count_at(1000)), method = "spearman")      # 1 = the same ranking of years

# ---- 11. What this leaves out ----

# - Counts of small fires follow who reported. Use fires of 100 acres or more, or acres, to compare years.
# - MTBS has no fires under 1,000 acres, adds the newest years late, and counts unburned islands as burned.
# - Status reports end in 2020, and FIRED's daily maps in March 2021. For later fires we have satellite detections (catalog/firms.qmd).
# - None of these say why a fire grew. That needs the weather, which is the next walkthrough: walkthroughs/data_2_prism_gridmet.R.
