---
title: "ERA5, ERA5-Land and URMA/RTMA download plan"
---

Status: proposed 2026-12-12, scripts written, not yet run on nimbus. Settings live in
`config.yml` (`era5:` and `urma:`), so domains, hours and variable lists can change without
touching code.

## Roles

| Dataset | Job in this project | Not for |
|---|---|---|
| ERA5-Land hourly (0.1°, ~9 km) | Hourly surface weather for fire dates before RAWS/URMA coverage (back to 1979); diurnal VPD and wind; layered soil moisture | Precipitation amounts at a place or on a day (area-wide monthly totals are close to PRISM, checked 2026-12-31); terrain detail |
| ERA5 pressure + single levels (0.25°, ~31 km) | Synoptic patterns: 500 hPa ridge/trough position, monsoon high, moisture flux and PW, stability (CAPE, K, Total Totals, Haines from T/q at 850/700/500), PBL height, gusts; weather typing (SOM, k-means) and composites through the lead-up to and during fire events; dry-thunderstorm days | Local amounts |
| URMA (RTMA fallback) hourly (2.5 km) | The spatial picture between RAWS stations on fire days, 2013 on | Climatology or trends (short record, analysis versions change); RAWS stays the ground truth |

PRISM and gridMET stay the primary daily surface grids.

## What gets downloaded

All times UTC. Period 1979-01 to last month for ERA5 products.

Storage on nimbus is ~209 GB in all (no free space left in the volume group), so ERA5 is split
into a **core set** that fits on nimbus and **extras** deferred to an external drive
(`era5: out_dir` in `config_local.yml`). All ERA5 products are requested as GRIB, ERA5's native
16-bit packing (2 bytes per value), so sizes are firm. (ERA5-Land as NetCDF hit the CDS cost limit
on 2026-12-13; GRIB has a higher limit, and the script now splits any request CDS calls too large.)

| Tier | Product (`config.yml`) | Dataset | Area (N, W, S, E) | Time step | Variables | Requests | Size |
|---|---|---|---|---|---|---|---|
| Core | `synoptic_pl` | reanalysis-era5-pressure-levels, GRIB | 50, -140, 15, -90, 201 x 141 cells | 00/06/12/18 | z, T, q, u, v, omega at 500, 700, 850 hPa | 575 | ~70 GB |
| Core | `synoptic_sl` | reanalysis-era5-single-levels, GRIB | same | 00/06/12/18 | MSLP, precipitable water, vertically integrated E and N water-vapour flux (IVT), CAPE | 575 | ~20 GB |
| Extra | `land` | reanalysis-era5-land, GRIB | 36, -117.5, 31, -108.5 (PRISM box), 91 x 51 cells | hourly | instant: 2 m T, 2 m dewpoint, 10 m u/v, surface pressure, skin T, soil water layers 1-4 (0-7, 7-28, 28-100, 100-289 cm); accum: total precip, solar down, evaporation, potential evaporation | 575 x 2 | ~55 GB |
| Extra | `regional_sl` | reanalysis-era5-single-levels, GRIB | 38, -120, 28, -105, 61 x 41 cells | hourly | CAPE, CIN, PBL height, K index, Total Totals, PW, instantaneous gust; max gust in past hour; convective and total precip | 575 x 3 | ~20 GB |
| Extra | `synoptic_jet` | reanalysis-era5-pressure-levels, GRIB | same as synoptic | 00/06/12/18 | z, u, v at 250 hPa | 575 | ~12 GB |
| Per fire day | URMA/RTMA | AWS `noaa-urma-pds`, `noaa-rtma-pds` | PRISM box on the native 2.5 km LCC grid, 359 x 265 cells | hourly, local days around fire dates | TMP, DPT, UGRD, VGRD, WIND, WDIR, GUST | per day | ~30 MB per day (~1.2 GB fetched); 1,000 days ≈ 30 GB |

Core = ~90 GB (`Rscript R/run_era5_download.R core`). Extras = ~90 GB more
(`... all` runs core first, then the extras in the order above). The script stops before the ERA5
disk drops below `era5: min_free_gb` (20 GB). Vertical velocity (omega) is in the core set for
ascent and dry-thunderstorm days.

Synoptic domain (decided by Mike 2026-12-12): 140-90 W, 15-50 N reaches from the eastern Pacific
(incoming troughs, cut-off lows) to the western Gulf of Mexico (monsoon moisture), and from central
Mexico (monsoon onset, Gulf of California surges) to the northern Great Basin (ridge position).

The synoptic products cover the full record, not only fire dates, because map typing needs
the whole climatology to define types; fire events are then placed on those types day by day
through their lead-up and burn period. RH at each level comes from T and q.

## Access

- **ERA5 and ERA5-Land: Copernicus CDS API through the R package `ecmwfr` (>= 2.0).** Free CDS
  account; personal access token in `~/.Renviron` as `ecmwfr_PAT` (never in git; this repo is
  public); accept the "Licence to use Copernicus Products" once on the CDS website. CDS subsets the
  area on the server, so only the box comes down. ERA5-Land allows one month per request.
  - Not ARCO-ERA5 on Google Cloud: its Zarr stores are chunked one time step per chunk over the
    whole globe, so 47 years over a small box means reading terabytes. ARCO also has no ERA5-Land.
  - Not Earth Engine for ERA5-Land: hourly exports over 47 years are slow and need Drive/GCS exports.
  - Open-Meteo (in the notebook) is still handy for quick point time series, not for grids.
- **URMA/RTMA: NOAA's public AWS buckets, no account or key.** URMA is the RTMA system rerun about
  6 hours later with late observations, so it is the better retrospective analysis. URMA starts
  2014-01-28 and RTMA 2013-03-19 on AWS; the script uses URMA and falls back to RTMA hour by hour,
  and records which served each hour in `raw/urma/inventory.csv`. Newer files have `.idx` indexes,
  so only the wanted fields are fetched by byte range. Earth Engine's `NOAA/NWS/RTMA` reaches back
  to 2011 if we ever need 2011-2013; not set up.

## Running on nimbus

```sh
# once: token (from https://cds.climate.copernicus.eu profile) and licence acceptance
echo 'ecmwfr_PAT=<token>' >> ~/.Renviron; chmod 600 ~/.Renviron
Rscript -e 'install.packages("ecmwfr")'

# tests: one month, one day
Rscript R/run_era5_download.R synoptic_sl 2024 2024 6
Rscript R/run_urma_download.R 2024-06-15

# full runs, one tmux session per product (CDS serves a few requests per user at once)
tmux new -s era5pl   'Rscript R/run_era5_download.R synoptic_pl 2>&1 | tee -a era5_pl_run.log'
tmux new -s era5sl   'Rscript R/run_era5_download.R synoptic_sl 2>&1 | tee -a era5_sl_run.log'
# ERA5 on the Seagate (ext4, mounted at /mnt/seagate): config_local.yml on nimbus
#   default:
#     era5:
#       out_dir: "/mnt/seagate/sonoran-fire-climate/era5"
# then core first, extras after:
tmux new -s era5all 'Rscript R/run_era5_download.R all 2>&1 | tee -a era5_all_run.log'

# URMA once we have a fire-date list (CSV with a `date` column; window from config.yml)
tmux new -s urma 'Rscript R/run_urma_download.R fire_dates.csv 2>&1 | tee -a urma_run.log'
```

ERA5 is ~4,000 CDS requests in all. Queue time per request varies from about a minute to much
longer when CDS is busy, so the full ERA5 set will likely take days; time the first year before
planning around it. ntfy alerts: start, finish, each product done, errors and short months only.

## Gotchas for analyses

- `regional_sl` instant files mix GRIB editions: K index and Total Totals are GRIB2 messages
  inside a GRIB1 file. `terra::rast()` skips them ("different geometry"); read them with
  Python cfgrib/xarray or eccodes, or extract them with `grib_copy -w shortName=kx/totalx`.

- ERA5-Land accumulations (precip, radiation, evaporation) are running totals since 00 UTC:
  difference consecutive hours; the 00 UTC value is the previous day's total. ERA5 single-level
  accumulations are per hour. Precip and evaporation are in metres.
- Recent months are ERA5T (preliminary); the script re-downloads the last 3 months on each run.
- URMA/RTMA days are local standard-time days (Arizona MST, UTC-7): local day D = 07 UTC on D to
  06 UTC on D+1. Layers are labelled with UTC valid times. GUST is missing before ~2014.
- URMA/RTMA lean on the model first guess where stations are sparse, so low-desert RH and wind
  extremes are smoothed. Compare with RAWS before trusting extremes.

## Open questions

1. ~~Synoptic domain and resolution~~ Decided 2026-12-12 (Mike): 140-90 W, 15-50 N at 0.25°, 6-hourly.
2. Start year: 1979 matches gridMET. ERA5 and ERA5-Land go back to 1950 if we want more
   pre-FOD context (FOD starts 1992); one config change.
3. Fire-date list for URMA: which fires (all FOD fires in the study area? size threshold?) and the
   window (default the day before to the day after).
4. ~~Free space~~ nimbus has ~209 GB: core (~80 GB) goes there; extras wait for an external drive.
