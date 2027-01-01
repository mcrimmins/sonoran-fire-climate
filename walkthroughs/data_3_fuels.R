# Walkthrough, data 3: how much grass grew each year, where, and how sure can we be?
#
# Goes with: catalog/rap.qmd, catalog/rpms.qmd        Time: about 35 minutes        Optional: nothing waits on it
# Data: yearly growth of grasses and forbs from satellites: RAP (1986-2025) and RPMS (2016-2025), on 4 km cells for the whole
#       study area and at full 30 m detail in two places that burned in 2005. Step 1 downloads one file of several MB, once.
#
# Run it a line at a time with Ctrl+Enter. The outline button at the top right of the editor lists the steps.
# LOOK = what to notice. TRY = something to change. Stuck, or curious? Tell Claude the step number.

# Needs the packages here, config and yaml:   install.packages(c("here", "config", "yaml"))
source(here::here("R/walkthrough_data.R"))
blue <- "#2a78d6"; orange <- "#eb6834"

# ---- 1. The data: one table per measure, cells down and years across ----

d <- walkthrough_data("fuels")
cells <- d$cells
length(cells$lon)                       # how many 4 km cells
cells$rap_annual[1:5, c("2002", "2003", "2004", "2005")]
# Growth is in pounds per acre of new dry matter in a calendar year. RAP splits it into annual grasses and forbs
# (rap_annual) and perennial ones (rap_perennial). RPMS gives one number for all vegetation.
# About 10 lb/acre is 1 g per square meter. 200 lb/acre is a thin cover, 1,000 a good stand of grass.

annual <- colMeans(cells$rap_annual, na.rm = TRUE); perennial <- colMeans(cells$rap_perennial, na.rm = TRUE)
years <- as.integer(names(annual))

# ---- 2. Forty years of growth ----

barplot(rbind(annual, perennial), las = 2, cex.names = 0.7, border = NA, col = c("#eda100", blue), legend.text = c("Annual", "Perennial"),
        args.legend = list(x = "topright", bty = "n", horiz = TRUE), ylab = "Growth (lb/acre)", main = "Study area average")
round(c(annual = sd(annual) / mean(annual), perennial = sd(perennial) / mean(perennial)), 2)      # swing relative to the mean
tail(sort(annual + perennial), 8)       # the eight years with the most growth
# LOOK: which of the two swings more? Annuals wait for a wet cool season, then can fill the gaps between shrubs, and those
#       gaps are what usually stops a desert fire. Is 2005 among the top years?

# ---- 3. Where it grows ----

show_cells <- function(v, title, breaks = c(-1, 50, 100, 200, 400, 800, Inf)) {
  color <- hcl.colors(length(breaks) - 1, "YlOrBr", rev = TRUE)[cut(v, breaks, labels = FALSE)]
  plot(cells$lon, cells$lat, pch = 15, cex = 0.45, col = color, asp = 1 / cos(33.3 * pi / 180), xlab = "", ylab = "", main = title)
  lines(d$study_area$lon, d$study_area$lat, col = "grey40")
}
par(mfrow = c(1, 2), mar = c(2, 2, 3, 1))
show_cells(rowMeans(cells$rap_annual, na.rm = TRUE), "Annual growth, average year"); show_cells(cells$rap_annual[, "2005"], "Annual growth, 2005")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# Darker is more: steps at 50, 100, 200, 400 and 800 lb/acre.
# LOOK: where is there grass even in an average year, and where only in 2005?

# RAP does not leave out farms and towns, and says not to use its numbers there
farm <- cells$farm_town > 0.25          # farmland, town or water on more than a quarter of the cell
mean(farm, na.rm = TRUE)
c(everything = mean(cells$rap_annual, na.rm = TRUE), without_farms_and_towns = mean(cells$rap_annual[which(!farm), ], na.rm = TRUE))
# LOOK: does it matter much for the whole area? Now think of one cell beside Yuma or Phoenix.

# ---- 4. What 30 m looks like ----

spot <- "Cave Creek burn"               # 3 km on a side, in the edge of the Cave Creek Complex, which burned in June 2005
p <- d$pixels[[spot]]
show_pixels <- function(v, title, top = 800) {
  m <- matrix(pmin(v, top), p$ncol)[, p$nrow:1]                             # image() draws from the bottom up
  image(p$lon, rev(p$lat), m, zlim = c(0, top), col = hcl.colors(20, "YlOrBr", rev = TRUE), asp = 1 / cos(33.3 * pi / 180), xlab = "", ylab = "", main = title)
}
par(mfrow = c(1, 2), mar = c(2, 2, 3, 1))
show_pixels(p$annual[, "2005"], paste(spot, "2005")); show_pixels(p$annual[, "2002"], paste(spot, "2002, a dry year"))
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
# LOOK: washes, slopes and bare patches. Fire spreads from one patch to the next, and that is what 4 km hides.

# What one 4 km number would say about this place, and what is underneath it
v <- p$annual[, "2005"]
mean(v, na.rm = TRUE)
quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
hist(v, breaks = 40, col = "grey75", border = NA, xlab = "Annual growth in 2005 (lb/acre)", main = ""); abline(v = mean(v, na.rm = TRUE), col = orange, lwd = 2)

# ---- 5. How much of the ground is grass at all? ----

matplot(p$cover$year, p$cover[c("AFG", "PFG", "SHR", "BGR")], type = "l", lty = 1, lwd = 2, col = c("#eda100", blue, "darkgreen", "grey60"),
        xlab = "", ylab = "Percent of the ground", main = spot)
abline(v = 2005, lty = 3)
legend("topright", c("Annual grass and forbs", "Perennial grass and forbs", "Shrubs", "Bare ground"), col = c("#eda100", blue, "darkgreen", "grey60"), lwd = 2, bty = "n")
# LOOK: RAP's cover is off by 3 to 10 points on average where it was checked. In how many years would the annual grass here still
#       be there if you took 10 points away? Trust the ups and downs over many cells more than any single amount.

# ---- 6. New growth is not the same as fuel ----

# A fire in June burns this spring's growth and whatever is left standing from last year. RAP has only new growth, so the
# project uses last year's total as a rough stand-in for what is left over.
total <- annual + perennial
left_over <- c(NA, head(total, -1))     # last year's growth, by hand
data.frame(year = years, new_annuals = round(annual), left_over = round(left_over))[years %in% 2003:2008, ]
plot(left_over, annual, pch = 16, col = "grey60", xlab = "Left over from last year (lb/acre)", ylab = "New annual growth (lb/acre)")
text(left_over, annual, years, pos = 3, cex = 0.6)
# LOOK: the worst mix is the upper right. Which years are there? How long grass really stands in this desert is an open question.

# ---- 7. Two products, one desert: do they agree? ----

both <- as.character(2016:2025)
rap <- cells$rap_annual[, both] + cells$rap_perennial[, both]; rpms <- cells$rpms[, both]
matplot(as.integer(both), cbind(colMeans(rap, na.rm = TRUE), colMeans(rpms, na.rm = TRUE)), type = "o", pch = 16, lty = 1, col = c(blue, orange),
        ylim = c(0, max(colMeans(rap, na.rm = TRUE), colMeans(rpms, na.rm = TRUE))), xlab = "", ylab = "Growth (lb/acre)")
legend("bottomleft", c("RAP (grasses and forbs)", "RPMS (all vegetation)"), col = c(blue, orange), lwd = 1, pch = 16, bty = "n")
cor(colMeans(rap, na.rm = TRUE), colMeans(rpms, na.rm = TRUE), method = "spearman")      # 1 = the same ranking of years
# LOOK: compare the ups and downs, not the heights. They measure different plants, and RPMS doesn't state its units (we assume lb/acre).

# Cell by cell: does each place have its good and bad years at the same time in both?
agree <- vapply(seq_along(cells$lon), function(i) if (sum(!is.na(rap[i, ] + rpms[i, ])) < 8) NA else
  suppressWarnings(cor(rap[i, ], rpms[i, ], method = "spearman", use = "complete.obs")), 0)
summary(agree)
show_cells(agree, "Same good and bad years? (darker = more alike)", breaks = c(-1.01, 0, 0.2, 0.4, 0.6, 0.8, 1))
# LOOK: where are they least alike? Those are places to be careful with any fuel number. Only ten years, so one year can move this a lot.

# ---- 8. RPMS quarters: take the largest, never the sum ----

q <- cells$rpms_quarter                 # the peak production seen in each quarter of the year
largest <- do.call(pmax, q)
mean(abs(largest - cells$rpms) <= 1, na.rm = TRUE)                          # share of cells where the largest quarter is the year's value
mean(Reduce(`+`, q), na.rm = TRUE) / mean(cells$rpms, na.rm = TRUE)         # what adding them up would do
peak <- apply(simplify2array(q), c(1, 2), function(z) if (anyNA(z)) NA else which.max(z))
round(100 * prop.table(table(factor(peak, 1:4, names(q)), rep(both, each = nrow(peak))), 2))      # percent of cells peaking in each quarter
# LOOK: Q1 is January to March. Years that peak then grew on winter rain. Which years peaked in the second half instead?

# ---- 9. When in the year does it grow? ----

s <- d$season                           # RAP every 16 days, one average for the study area
s$doy <- as.integer(format(s$date, "%j")); s$year <- as.integer(format(s$date, "%Y"))
normal <- aggregate(cbind(annual, perennial) ~ doy, s, mean)
matplot(normal$doy, normal[-1], type = "l", lwd = 2, lty = 1, col = c("#eda100", blue), xlab = "Day of the year", ylab = "Growth in 16 days (lb/acre)", main = "Average year")
legend("topright", c("Annual", "Perennial"), col = c("#eda100", blue), lwd = 2, bty = "n")
one_year <- s[s$year == 2005, ]
plot(one_year$doy, one_year$annual, type = "l", lwd = 2, col = orange, ylim = c(0, max(one_year$annual, normal$annual)), xlab = "Day of the year", ylab = "Annual growth in 16 days (lb/acre)")
lines(normal$doy, normal$annual, lwd = 2, col = "grey60"); legend("topright", c("2005", "Average"), col = c(orange, "grey60"), lwd = 2, bty = "n")
# LOOK: when does spring growth stop? The yearly total counts growth after that too, so grass that came up in August 2005 is in the
#       2005 number but was not there for the June fires. For a fire in June, add up only what grew before it.
before_june <- tapply(ifelse(s$doy < 152, s$annual, 0), s$year, sum); all_year <- tapply(s$annual, s$year, sum)
round(before_june / all_year, 2)        # share of the year's annual growth that came before June

# ---- 10. After a fire ----

after <- colMeans(p$annual, na.rm = TRUE); area <- annual[names(after)]
plot(years, after / area, type = "o", pch = 16, col = ifelse(years > 2005, orange, "grey50"), xlab = "", ylab = "Times the study area average", main = spot)
abline(v = 2005, lty = 3)
c(before = median((after / area)[years < 2005]), since = median((after / area)[years > 2005]))
# Dividing by the study area's average takes out wet and dry years, which the two share.
# LOOK: does this place grow more annual grass after the fire than before? More grass would make the next fire easier.
#       It is one place, so it can raise the question but not settle it.

# ---- 11. Change something ----

# TRY: the other place, low desert that burned in the Goldwater fire of June 2005. Set spot <- "Goldwater burn" in step 4, then run
#      steps 4, 5 and 10 again. Neither place has another large fire on record since 1984.

# TRY: how much grass is enough to carry a fire? Change the number and see which years have a lot of ground above it.
enough <- 300
round(100 * colMeans(cells$rap_annual + cells$rap_perennial >= enough, na.rm = TRUE))      # percent of cells, by year
# LOOK: try 200 and 500. Does the same set of years come out on top? That matters more than the number you pick.

# ---- 12. What this leaves out ----

# - Both products are models built on satellite images, and both are probably least certain in the sparse low desert.
# - Buffelgrass counts as a perennial, with the native grasses. Neither product names species.
# - Growth says nothing about when the grass dried out. That is a separate piece of work (docs/walkthroughs.md, spring drying dates).
# - Grown and dry, it still needs a start and the right hours of weather. That is the next walkthrough: walkthroughs/data_4_era5.R.
