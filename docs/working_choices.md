---
title: "Working choices to revisit"
toc: true
---

The definitions and assumptions our results rest on, kept in one place so we can come back to them. Each could reasonably have been set differently. When a result looks surprising, or before we rest a conclusion on it, check here for the choices behind it.

**Status** is one of:

- **Confirmed:** Mike agreed to it. It stays until we have a reason to change it.
- **Fine for now:** good enough to work with, and expected to be looked at again.
- **Not confirmed:** a starting value that the team hasn't agreed to yet.

## Study area and seasons

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Study area:** the larger exploratory boundary, Arizona and California. The official project boundaries are used to narrow results. | It covers the whole Sonoran desertscrub, and the official layers fit inside it. | Confirmed Dec 14, 2026 | Results differ inside the official boundary | `study_area` in `config.yml` |
| **Seasons in whole months:** dry foresummer April–June, monsoon July–September, cool season October–March. | Simple to explain, and nearly as good as the best three-way split (77% against 78%). | Confirmed Dec 22, 2026 | A result depends on fires or weather near a season's edge | `seasons.yml` |
| **Fire year from October 1.** | Matches the water year and the cool season. About 5% of large fires start within 30 days of it, against 2% for November 1. | Confirmed Dec 28, 2026 | A large fire near October 1 decides a result. King Valley (October 2005) is one | `seasons.yml` |
| **The same season dates every year,** instead of each year's own. | Both describe daily weather about equally well. | Confirmed Dec 29, 2026 | We test whether the monsoon's start matters for fire | `seasons.yml` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Fires

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Crossing fire:** at least 5% of a fire's acres lie on each side of the desert's edge. | Drops fires that only touch the edge, and keeps large ones with a small desert share. A 1% cutoff gives 120 crossing fires, 5% gives 99 and 10% gives 73. | Confirmed Dec 28, 2026 | A finding about crossing fires changes at 1% or 10% | `crossing_fires: min_share` |
| **Uphill fire:** the part outside the desert is at least 500 ft higher than the part inside, comparing middle elevations. | Separates fires that climbed from those on river bottoms and level ground. | Confirmed Dec 29, 2026 | We study which way crossing fires ran | `crossing_fires: min_rise_ft` |
| **Near the uplands:** desert within 3 miles of land at 3,000 ft or higher outside the study area. | A simple way to pick out the desert's edge with higher country. It is 11% of the desert. | Confirmed Dec 28, 2026 | We compare fire with fuel or rain directly, which may replace distance | `fire_landscape: upland_ft`, `distance_mi` |
| **Open desert:** 25 miles or more from that land. The desert in between is left out of the climate comparison. | Keeps the two areas clearly apart. It is 44% of the desert. | Confirmed Dec 28, 2026 | The land in between turns out to matter | `fire_landscape: distance_mi` |
| **Big and quiet fire years:** the top quarter and the bottom third of years, ranked in each area by acres of large fires that started April to September. | Gives 10 big years. Every quiet year so far had no large fire at all, so ties count as quiet. | Fine for now, Dec 28, 2026 | We predict acres or odds directly, or add fires under 1,000 acres | `fire_climate: big_share`, `quiet_share` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Spring curing dates

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Half dried:** half of the spring rise in greenness (NDVI) is gone. **Dried out:** 15% is left. | The levels NASA uses in its yearly phenology product. | Not confirmed, proposed Dec 31, 2026 | We have field curing or fuel moisture records to compare with | `curing: cured_left` in `config.yml`, `R/build_curing.R` |
| **Dry means the pixel's usual foresummer low,** the median over 2003–2022, or that year's own low if lower. | With only each year's own low, every year would look dry by July 1. | Not confirmed, proposed Dec 31, 2026 | A place changed for good, such as after a large fire | `curing: dry_years` |
| **When a date is trusted:** greenness rises and falls by at least 0.03 and 4 times the pixel's noise, with no more than 40 days between clear views. | On made-up curves near this limit, dates miss by about a week. Other limits change how much land has a date, not the dates. | Not confirmed, proposed Dec 31, 2026 | A result depends on places with little spring growth | `curing: min_amount`, `min_noise`, `max_gap_days` |
| **Smoothing strength** of 10. | On made-up curves, dates come out less than a day late on average. In two test years, 3 or 30 moved dates 2 to 4 days. | Not confirmed, proposed Dec 31, 2026 | Differences of a few days matter | `curing: lambda` |
| **A 4 km cell is used** when at least 25% of its pixels have a date. | Keeps cells where only part of the land grew. | Not confirmed, proposed Dec 31, 2026 | Maps look patchy or are read for single cells | `curing: min_share` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Fuel and fire

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Leftover fuel** is RAP's grass and forb production for the calendar year before the fire season. | It all grew before the season. The fire year's own figure includes growth after it. | Not confirmed, proposed Jan 1, 2027 | We can estimate how much is grazed or decays | `R/build_curing_fire.R` |
| **Dates are not taken from burned land:** a cell is left out when more than 1% of it burned before the monsoon that year, and places use the middle date of the unburned cells around them. | A fire turns land brown and would look like early drying. | Not confirmed, proposed Jan 1, 2027 | A result rests on places next to large fires | `curing_fire: burned_max`, `window_cells` |
| **Dried early or late:** at least 10 days from a place's usual date. | Dates can miss by about a week. | Not confirmed, proposed Jan 1, 2027 | A result changes at 7 or 14 days | `curing_fire: late_days` |
| **More or less leftover fuel than usual:** above 1.25 or below 0.75 times the place's median. | A plain split that compares a place with itself. | Not confirmed, proposed Jan 1, 2027 | A result changes with other limits | `curing_fire: leftover_ratio` |
| **Enough fuel to burn:** the leftover fuel that 75% of the burned acres had at least. | Describes where fires did burn. It is not a physical limit, and a few large fires decide it. | Not confirmed, proposed Jan 1, 2027 | A fuels partner can suggest a limit | `curing_fire: enough_share` |
| **More or less spring growth than usual:** the same limits, 1.25 and 0.75 times the place's median, taken from the unburned cells around it. | One rule for both kinds of fuel, so each can be compared with the other held equal. | Not confirmed, proposed Jan 1, 2027 | A result changes with other limits, or with more than three classes | `curing_fire: leftover_ratio` |
| **Fuel-rich years:** the top third for spring growth, or for the share of the desert with enough leftover fuel. | Keeps both kinds of fuel in view. With 24 years, a third leaves enough to compare. | Not confirmed, proposed Jan 1, 2027 | A year just inside or outside the third decides a result | `R/build_curing_fire.R` |
| **Drying wind:** vapor pressure deficit times wind speed, as daily averages. A drying-wind day is in the top 10% of April to September days. | A simple measure of days that dry fuel and push fire. Hourly peaks would be better. | Not confirmed, proposed Jan 1, 2027 | We work with hourly weather on fire days | `quiet_years: bad_day` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Fuel amounts and product agreement

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Usual growth** is a pixel's median RAP grass and forb growth, 1991–2020. | The same normal years as the climate data. A median, because a few very wet years would pull an average up. | Not confirmed, proposed Jan 1, 2027 | We compare with analysis 07, which uses 2001–2024 | `fuel_summary: normal_years` in `config.yml` |
| **RAP and RPMS agree** at a place when the rank correlation of their years is at least 0.56, 2016–2025. | Two unrelated records would reach that at about 5% of places. | Not confirmed, proposed Jan 1, 2027 | More years are available, or a result rests on where they agree | `fuel_summary: agree_r` |
| **The two are compared as a percent of their own average,** never as amounts. | They measure different plants, and RPMS doesn't state its units. | Not confirmed, proposed Jan 1, 2027 | The provider confirms the units | `R/build_fuel_summary.R` |
| **Fuel limits** of 100, 200, 300 and 500 lb/acre, for the share of a cell with at least that much. | A spread of values, so a result can be checked at several. None is a known limit for carrying fire. | Not confirmed, proposed Jan 1, 2027 | A fuels partner can suggest a limit | `fuel_summary: limits` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Hourly fire weather

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **Fire weather hours** are past three cutoffs at once: a place's own warmest, driest and windiest quarter of all April–September hours, 1991–2020. This is not the published Hot-Dry-Windy Index. | ERA5-Land wind is too low for fixed limits but follows changes well. The dry cutoff comes out near the 15% humidity of Red Flag criteria. In a ten-year trial, the top tenth of all three left only about 20 hours a year. | Not confirmed, proposed Jan 1, 2027 | We compare fire days with ordinary days, or managers name limits they use | `fire_weather: hot`, `dry`, `windy` in `config.yml` |
| **Strong wind** is a place's windiest tenth of those hours. | A stricter level kept beside the first, so results don't hang on one wind cutoff. | Not confirmed, proposed Jan 1, 2027 | Station normals give us real wind speeds to match | `fire_weather: strong` |
| **The same cutoffs all year.** How unusual a day is for the season is given separately, as the rank of its VPD × wind. | Fuel dries by the actual heat and humidity, not by how unusual they are. | Not confirmed, proposed Jan 1, 2027 | We study cool-season fires | `fire_weather: cutoff_seasons` |
| **A spell** is hours in a row, and one hour below a cutoff ends it. It counts for the day it starts. | The simplest rule. | Not confirmed, proposed Jan 1, 2027 | Long wind events turn out to be split into pieces | `R/build_fire_weather.R` |
| **A day counts** when it has at least 3 such hours. | The duration in Red Flag criteria. | Not confirmed, proposed Jan 1, 2027 | A result changes at 2 or 6 hours | `fire_weather: long_hours` |

: {tbl-colwidths="[30,27,13,18,12]"}

## Climate

| Choice | Why | Status | Revisit when | Set in |
|---|---|---|---|---|
| **"Normal" is 1991–2020** for all drought indices. | The current standard, so results compare with other products. | Confirmed Dec 27, 2026 | We read a long-term trend. Warming makes years after 2020 look drier against this baseline | `drought: baseline_years` |
| **Drought windows** of 30, 91, 182, 365 and 730 days. | 91 and 182 days match the seasons. | Confirmed Dec 29, 2026 | A signal builds over some other length of time | `drought: windows` |
| **Wet and dry seasons:** an SPI of 0.5 or more is wet, and −0.5 or less is dry. | Splits the years into three usable groups. | Confirmed Dec 29, 2026 | The count of big years after wet seasons is used as evidence | `fire_climate: wet` |
| **Daily index thresholds:** a soil layer that holds 50 mm, growth between set wetness and night temperature limits, growth that fades over 365 days, and 10 mm for a soaking spell. | Starting guesses, the same for every place. | Confirmed Dec 29, 2026, as starting guesses | Before any conclusion rests on one of these indices, or a partner can advise on desert plants. [Page 05](../analyses/05_climate_before_big_fire_years.qmd) tries other values | `daily_indices`, `fire_climate: daily_variants` |
| **Stations used for normals:** wind, temperature and humidity in at least 75% of hours, in at least 10 of the years 2014–2025. Stations that also manage this in every calendar month are the core set; the others are used only in the months that do. RAWS and Synoptic stations follow the same rule, and RAWS hours that FEMS estimated count as missing. | The longest period most station networks share. | Confirmed Dec 29, 2026 | We compute station normals | `R/station_screen.R` |
| **Station wind at 10 m:** RAWS wind, measured at 20 ft, is multiplied by 1.10 before comparing with ERA5-Land or gridMET. | Standard wind profile over open desert scrub (roughness 0.05 m); smoother or rougher ground gives 1.08 to 1.16. | Proposed Dec 31, 2026 | A result depends on the size of the wind difference | `wind_check: height_factor` |

: {tbl-colwidths="[30,27,13,18,12]"}

Names such as `fire_climate: wet` are settings in `config.yml`.

## Changing a choice

1. Change the setting, then re-run the analyses that use it. For seasons, add a new version in `seasons.yml` and keep the old one.
2. Update the row here with the new status and date.
3. Add a line to the [decision log](decision_log.md) saying what changed and why. The log keeps the history, and this page shows only what we use now.

Limits that come with the data themselves, such as MTBS covering only fires of about 1,000 acres or more, are under [Cautions](../catalog/cautions.qmd).
