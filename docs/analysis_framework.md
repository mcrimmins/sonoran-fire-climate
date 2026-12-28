---
title: "Analysis framework"
---

A living plan for how the fire–climate analyses build from simple to complex. Each rung is attempted only when the one below it leaves a question unanswered. Add to it as the team discusses; record settled choices in the [decision log](decision_log.md).

## Ground rules

- **Weather and climate are the research target.** Fuel, vegetation and remote-sensing products (RAP, RPMS/Fuelcast, RCMAP, NDVI, LANDFIRE) are used as published inputs or stratifiers, with their limitations documented.
- **Three fire sets, every time:** all fires, lightning-caused, and human-caused (FPA FOD cause), because their weather controls differ.
- **Organized by decision horizon:** *plan* (years to seasons), *mitigate* (months to weeks), *respond* (days to hours). Each analysis states which horizon it informs.
- **Seasons first.** Lag and pathway analyses use the season definitions from `analyses/01`.
- **Judge indicators like forecasts.** Any candidate early-warning indicator is scored out of sample against climatology (see rung 5d).

## The ladder

| Rung | Approach | Main question | Horizon |
|---|---|---|---|
| 1 | Fire and climate climatology | When, where and how big are Sonoran fires? | Plan |
| 2 | Composites and superposed epoch analysis | What climate sequence precedes fire dates and big fire years? | Plan, mitigate |
| 3 | Lagged regression (DLNM, GLM) | How much, at what lag, and with what thresholds? | Plan, mitigate |
| 4 | Machine learning, read through SHAP | Do nonlinear interactions add skill that rungs 2–3 miss? | Plan, mitigate |
| 5 | Innovative options | Pathways, synoptic types, compound extremes, hourly fire days, forecast skill | All |

### 1. Climatology

- Fire counts, area burned and large-fire frequency by day of year, month and fire year, for the three fire sets; which fires count as "Sonoran" (domain, elevation cutoff).
- Climate climatology and regional gradients (winter vs monsoon rain share, monsoon onset, VPD), ENSO context.
- FOD reporting inhomogeneities over time and space, so later rungs don't fit trends in reporting.
- **Output:** season definitions, fire-year boundary, analysis subregions, baseline rates every later rung compares against.

### 2. Composites and superposed epoch analysis

- Replicate the seasonal antecedent analysis of Crimmins et al. 2025 (the "EI paper") for this domain.
- Fire-date-centered composites of precipitation, VPD, temperature, wind and NFDRS indices (ERC, fuel moisture) at daily to multi-season lags, against climatology and random-date controls (bootstrapped).
- Large vs small fire years; lightning vs human fires.
- **Synoptic composites** from ERA5 (500 hPa heights and winds, 700 hPa moisture, surface pressure, precipitable water, low-level wind) from about two weeks before ignition through the main growth days, for the three fire sets and large vs small fires, with anomalies against a day-of-year climatology. These are the baseline for the map typing in rung 5e.
- **Output:** which antecedent windows matter, and their sign; a short list of candidate predictors.
- **Predictors:** daily [SPI, SPEI and EDDI](../catalog/drought.qmd), and the [daily indices](../catalog/daily_indices.qmd) of how a season unfolds: growth days, growth memory, the drying clock and rain rhythm.

### 3. Lagged regression

- **Distributed lag nonlinear models (DLNMs)** for antecedent precipitation, SPI/SPEI and VPD over seasonal lags: shape of the response at each lag, with confidence bands.
- **GLMs/GAMs** for fire counts (Poisson or negative binomial) and area burned (e.g., hurdle or log-normal for large fires), with season and subregion terms.
- **Output:** interpretable effect sizes and thresholds managers can use ("cool-season precipitation above X% of normal raises next-season large-fire odds by Y").

### 4. Machine learning, where it fits

- Gradient boosting or random forests on lagged climate features from rungs 2–3 (plus published fuel products as inputs).
- Read the models through SHAP values, partial dependence and interaction plots to find nonlinear interactions such as wet winter × hot, dry June.
- Purpose is **discovery and checking**, not the end product: if ML beats the rung 3 models out of sample, the interaction it found gets built back into an interpretable model.
- Blocked cross-validation by year (and space) to avoid leakage from autocorrelation.
- Structural equation models (SEM) are an option for testing the climate → fuel → fire chain explicitly, using published fuel products as the mediator.

### 5. Innovative options

Pick up as questions call for them.

a. **Sequence clustering or hidden Markov models** of seasonal wet/dry pathways (previous winter → monsoon → fall → winter → spring → fire season): which pathway types precede active fire years, and how often each occurs. *Plan.*

b. **Compound-event analysis with copulas:** joint probability of high antecedent fine-fuel conditions and extreme fire weather, and whether that joint risk has changed. *Plan, mitigate.*

c. **Hourly "fire-day" classification** from RAWS and RTMA in windows around fire dates: what separates large-growth days from ordinary ignition days (wind, RH, Haines-type instability, dry lightning at monsoon onset). *Respond.*

d. **Forecast-style skill scores:** ROC/AUC, Brier and Brier skill scores, reliability diagrams for each candidate indicator, using hindcasts. This is how indicators get compared and how they're presented to managers. *All horizons.*

e. **Synoptic map typing** around fire events, from ERA5 and supporting data (soundings, RTMA, GOES GLM). Classify daily (or 6-hourly) circulation patterns over the whole record, by season, with self-organizing maps (SOMs) or k-means on fields such as 500 hPa heights, 700 hPa moisture and precipitable water. Then compare how often each type occurs in the lead-up to fires, on ignition days and during growth days against its climatological frequency, separately for lightning and human fires, and track type sequences into and through events (e.g., dry southwest flow and troughs in spring, monsoon ridge position and moisture surges at onset). Types are something forecasters already recognize, so they can link our findings to forecast guidance. *Respond, mitigate.*

## Wall-to-wall risk: fuel-rich, fire-poor

Fire records show where fires happened, not where they could have. The domain also needs a view of risk everywhere, including places and years with plenty of fine fuel but little or no fire, and why (Mike, 2026-12-16). Example: a wet winter grows widespread annual fuels, but they don't cure before the spring wind season, or monsoon rain arrives first.

- **Unit:** PRISM 4 km cell × fire year (or season), wall to wall, including cells that never burned.
- **Ingredients per cell-season,** each from a published product and kept separate so the explanation stays readable:
  - *Fuel amount:* RAP annual production (AFG, PFG, herbaceous total) of the current and previous year (carryover), with RPMS as a second opinion.
  - *Fuel continuity:* RAP cover (AFG + PFG vs bare ground).
  - *Curing timing* (below).
  - *Fire weather after curing:* days of high ERC, VPD and wind (gridMET, RAWS).
  - *Ignitions:* lightning (SWDI/GLM) and human proxies (roads, population), so "no fire" from no ignition is not read as "no risk".
- **Contrasts:** fuel-rich cell-seasons with fire vs without. Compare curing timing, fire weather and ignitions (composites first, rung 2, then GLM/GAM, rung 3).
- **Uncertainty limits the claims.** RAP is least certain in sparse low desert, FOD misses or mislocates small fires, and the 16-day series are coarse. So:
  - work at the coarsest unit that answers the question (subregion before 4 km cell);
  - require agreement between products (RAP vs RPMS, gridMET vs RAWS) before calling a cell-season fuel-rich or dry;
  - treat "no fire" as "no recorded fire";
  - report results as probabilities with intervals, not as single maps.

### Curing proxies (simple first)

Curing is a fuel property, so we only derive simple timing indices from published fuel and weather data, not a curing model.

1. **From 16-day RAP production (AFG):** the period of the spring production peak, then the *curing date* = first 16-day period after the peak when AFG production falls below 10% of the peak (growth has stopped). Report days from the curing date to the fire season's high-wind and high-ERC period. Also: share of the year's AFG production made by a fixed date (e.g., April 30).
2. **From weather (gridMET, PRISM):** after the spring production peak, *days since the last soaking rain* (≥ 0.25 in) and cumulative VPD or reference ET since then; fm100 and ERC percentiles. These run daily, so they also work in real time.
3. **From MODIS 250 m NDVI (every 8 days, 2000 on; `R/download_modis_ndvi.R`):** for each season (winter-spring and monsoon) the composite of peak NDVI, then the *curing date* = first composite after the peak when relative greenness falls below a threshold (e.g. 20) or NDVI returns to within 10% of the season's base. Unlike RAP 16-day production this is wall to wall at 250 m and runs through 2026, so it also maps curing inside and outside fire perimeters. Relative greenness and NDVI anomalies (4 km) give "greener or browner than usual for the date" directly.
4. **From the USGS weekly grass maps (30 m, March-September, 2016 on; `R/download_rcmap_eag.R`):** the share of the year's grass and forb cover that has cured, senesced / (green + senesced), by week. The most direct curing measure here, but short and blind to fall, so its main use is to check the MODIS dates.
5. **Check against observations later,** if partners have them (phenocams, field curing observations, NFDRS herbaceous fuel moisture from RAWS with fuel model V).

The 16-day production on the PRISM grid comes from an Earth Engine export (`R/export_rap16day_gee.R`). The 0.25° API cells (`R/download_rap.R`) are enough for subregion-level testing.

## Fire event summaries

A storytelling product for managers: for a chosen fire, one page that walks from the multi-year climate setup down to the hour-by-hour weather through the event, with time series and maps at each scale.

| Window | Story it tells | Data |
|---|---|---|
| Years to seasons before | Wet periods and fine-fuel build-up, drought and curing | PRISM (precipitation, SPI/SPEI percentiles), gridMET (VPD, ERC), RAP annual and 16-day production and cover |
| Weeks to days before | Drying, the synoptic setup, moisture or wind events | gridMET, ERA5 synoptic maps and type sequence (rung 5e) |
| Ignition through growth | Wind, RH, temperature and lightning on ignition and big-growth days | RAWS and URMA hourly, GOES GLM, fire perimeters/progression where available |

Each panel is shown against its climatology (percentile or anomaly), so it reads as "how unusual was this?". It draws on rungs 1, 2 and 5e and is built from one reusable template.

**Path:** prototype on one well-known fire as a Quarto page on the project site; refine the template across a few fires (lightning and human, large and small); then condense to 1–2 page infographic fact sheets for managers.

## How rungs map to products

| Horizon | Lead time | Main rungs | Possible product |
|---|---|---|---|
| Plan | Years to seasons | 1, 2, 3, 5a, 5b | Seasonal risk outlook from antecedent precipitation and pathway type |
| Mitigate | Months to weeks | 2, 3, 4, 5d, 5e | Pre-season indicator tracking (precipitation accumulation, VPD, ERC) |
| Respond | Days to hours | 2, 5c, 5d, 5e | Fire-day weather thresholds and fire-favorable synoptic types by season and cause |
| All (after-action, briefings) | Years to hours, per fire | 1, 2, 5e | Fire event summaries: web page, then 1–2 page fact sheet |

## Open questions

- Fire unit: individual fires, gridded counts/area per fire year, or both? What size threshold defines a "large" fire here?
- Spatial unit: whole domain, subregions from `analyses/01`, or grid cells (and how to handle sparse fires per cell)?
- Which drought indices and accumulation windows enter rungs 2–3? (Baseline for all of them: 1991–2020, decided 2026-12-27.)
- How to treat FOD reporting changes and the shorter record of some inputs (e.g., RCMAP-EAG, GLM)?
- Hindcast design for skill scores: which years held out, which reference forecast?
- Fire event summaries: which fire to prototype first, and which panels a manager actually needs on a 1–2 page fact sheet?
- Synoptic typing: which fields, domain size, daily or 6-hourly, number of types, and whether to type the whole year or each season separately?
- Where seasonal climate forecasts and CMIP6 scenarios plug in (applying rung 3 relationships to forecasts or projections).
- Curing: which proxy (production-based or weather-based) holds up, and is a 16-day step fine enough for spring curing?
- Matt's language and tools, and how R and other code share `analysis_ready/` products.
