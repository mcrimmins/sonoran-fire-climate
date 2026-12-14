---
title: "Decision log"
---

Each decision with date, who decided, and why. Analysis-ready products are versioned against these.

| Date | Decision | Who | Reason |
|---|---|---|---|
| 2026-12-10 | Common climate grid is PRISM daily at 4 km | Mike | 800 m adds no precipitation information and little for seasonal questions; matches gridMET; pull 800 m points only if a specific analysis needs them |
| 2026-12-10 | Hourly data (RAWS, RTMA) only in windows around fire dates, for respond-horizon questions | Mike | Keeps volumes small; daily data answers plan and mitigate questions |
| 2026-12-10 | Fuel, vegetation and fire products used as published, with documented limitations | Mike | Team expertise is weather and climate; fuel questions go to partners |
| 2026-12-10 | Analyses run for all fires combined, and lightning- and human-caused fires separately | Mike | Different weather controls (spring wind vs monsoon-onset lightning) |
| 2026-12-10 | Seasons defined from data before pathway analyses (analyses/01) | Mike | Every lag and sequence analysis depends on season definitions |
| 2026-12-10 | Fire year proposed as Oct 1 - Sep 30 (water year), pending analyses/01 | Mike (proposed) | Matches water-year summaries; fall has fewest fires |
| 2026-12-10 | No NLDN access; use FOD cause, NCEI SWDI daily tiles, GOES GLM | Mike | NLDN is licensed |
| 2026-12-10 | Analyses by Mike Crimmins and Matt Meko; code in Quarto (Mike in R) | Mike | |
| 2026-12-10 | PRISM download box widened to 117.5-108.5 W, 31-36 N | Mike | Covers the exploratory study area (Brown & Lowe Sonoran desertscrub in EPA L3 Sonoran + Mojave) with ~0.5 deg buffer, in case the official boundary is larger |
| 2026-12-10 | Core domain = Arizona portion of the exploratory study area; California Colorado Desert kept as a comparison region | Mike | CA is winter-rain dominated with little monsoon, ~10% of area burned, different managers; useful as a winter-only contrast |
| 2026-12-10 | Map precipitation seasonality (amount, share, timing) and peak NDVI timing across the region in analyses/01 | Mike | Captures summer- vs winter-rain gradients and vegetation response for stratifying analyses |
| 2026-12-11 | gridMET daily fire-weather and NFDRS variables (pr, tmmx, tmmn, rmax, rmin, sph, vpd, vs, th, srad, pet, erc, bi, fm100, fm1000), 1979-present, clipped to the PRISM box on the native gridMET grid | Mike | Adds wind, humidity and NFDRS indices PRISM lacks; EDDI deferred (gridMET serves it as pentad drought files, not daily yearly files) |
| 2026-12-11 | Derive drought indices ourselves from daily data instead of using gridMET's pentad drought products: SPI from PRISM daily precip; SPEI and EDDI from gridMET pet (grass reference ET); accumulation windows matched to the analyses/01 season definitions and to fire dates; one documented baseline period for all indices; no PDSI | Mike | Lets windows line up with our seasons and fire dates rather than fixed 5-day/monthly steps; one consistent baseline; PDSI's fixed soil-water model and long memory add little for fine-fuel questions |
| 2026-12-11 | Download hourly RAWS (FEMS weatherObs) for all stations in the PRISM box over their full period of record, as served (no QC), one file per station per UTC year; hourly analyses still focus on windows around fire dates | Mike | Volumes are small, and a full record gives each station's climatology for judging fire-date conditions |
| 2026-12-11 | Also download station NFDRS outputs from FEMS (nfdrsObs) for fuel models V (grass) and Y (timber), same stations and period as the hourly weather | Mike | V suits desert grass fuels; Y matches NFDRSChartBuilder and agency practice; complements gridMET NFDRS (fuel model G) |
| 2026-12-12 | ERA5-Land hourly (study box, 1979-present) and ERA5 synoptic (140-90 W, 15-50 N, 0.25 deg, 6-hourly) plus regional hourly stability/gust fields, from the CDS API; full record for map typing; see docs/era5_urma_download_plan.md | Mike (domain and 0.25 deg grid chosen 2026-12-12) | Hourly weather before RAWS/URMA, synoptic typing and stability fields that PRISM/gridMET lack; CDS subsets on the server, ARCO Zarr would read whole-globe chunks |
| 2026-12-12 | Gridded hourly analysis from URMA (RTMA fallback) via NOAA AWS buckets instead of Earth Engine RTMA | Proposed, pending Mike | No account needed, runs headless on nimbus; URMA adds late observations; costs 2011-2012 (Earth Engine only) |
| 2026-12-12 | ERA5 core set on nimbus = synoptic z/T/q/u/v at 500/700/850 hPa plus MSLP, PW, IVT, CAPE (6-hourly, GRIB, ~80 GB); ERA5-Land, regional hourly and 250 hPa deferred to an external drive | Proposed, pending Mike | nimbus has ~209 GB with no free space in the volume group; map typing comes first |
| 2026-12-14 | Data catalog: one Quarto page per dataset (catalog/), data folders set per dataset in config.yml (datasets:, read with data_path()), rendered on nimbus and published to GitHub Pages from the gh-pages branch with quarto publish; freeze results stay on nimbus | Mike asked for the catalog; publishing route proposed | Data only exist on nimbus, so CI cannot render; one script refreshes and publishes; paths change in config only |
| 2026-12-14 | Keep the larger exploratory polygon (Brown & Lowe desertscrub, AZ + CA) as the primary analysis domain; the official project boundary (EPA L3 Sonoran Basin and Range, AZ, minus land above 3000 ft or 4000 ft; both versions downloaded) is used to refine analyses by subsetting or masking results | Mike | Official layers fit inside the existing download box, so no downloads need extending |
