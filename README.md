# sonoran-fire-climate

Code and lab book for the ABOR Fire in the Sonoran wildfire–climate component (Mike Crimmins, Matt Meko).

## First-time setup (R)

1. Open `sonoran-fire-climate.Rproj` in RStudio.
2. Install and initialize renv, then the core packages:
   ```r
   install.packages("renv")
   renv::init(bare = TRUE)
   install.packages(c("here", "config", "terra", "sf", "dplyr", "ncdf4", "ggplot2", "arrow", "quarto",
                      "rmarkdown", "knitr", "data.table", "R.utils", "httr", "readxl",
                      "tidyr", "scales", "maps", "jsonlite"))
   renv::snapshot()
   ```
3. Optional: create `config_local.yml` (not in git) to point at shared data, e.g.
   ```yaml
   default:
     raw_dir: "R:/sonoran-fire-climate/raw"
     datasets:
       era5: { dir: "/mnt/seagate/sonoran-fire-climate/era5" }   # one dataset elsewhere
   ```
4. Download first datasets:
   ```r
   source("R/download_fpa_fod.R"); fod <- get_fpa_fod()
   source("R/download_ics209.R"); get_ics209(); build_ics209()      # incident status reports, 1999-2020
   source("R/download_mtbs.R"); get_mtbs(); build_mtbs_fires()      # MTBS large fires, linked to FOD
   source("R/download_fired.R"); get_fired(); check_fired_mtbs()    # daily growth of large fires (save the zip first, below)
   source("R/download_prism_daily.R"); get_prism_year("ppt", 2024)   # test one year first
   source("R/download_gridmet_daily.R"); get_gridmet_year("erc", 2024)
   ```
   Long downloads run headless, e.g. in tmux on a server (both resume where they stopped):
   ```sh
   Rscript R/run_prism_download.R
   Rscript R/run_prism_monthly_download.R ppt 1895 1895   # PRISM monthly: one year first
   Rscript R/run_prism_monthly_download.R           # PRISM monthly, 1895-present; rerun to update
   Rscript R/run_gridmet_download.R erc 2024 2024   # test one file first
   Rscript R/run_gridmet_download.R                 # all variables in config.yml, 1979-present
   Rscript R/run_lightning_download.R 2024 2024     # daily lightning tiles (NCEI): one year first
   Rscript R/run_lightning_download.R               # lightning, 1987-present (minutes, ~500 MB)
   Rscript R/run_firms_download.R 2024 2024 VIIRS_SNPP   # satellite fire detections: one sensor-year first (needs key, below)
   Rscript R/run_firms_download.R                   # FIRMS, all sensors, 2000-present
   Rscript R/run_rcmap_eag_download.R test         # weekly green, cured and invasive annual grass cover: 3 weeks first
   Rscript R/run_rcmap_eag_download.R              # the same, every week 2016-present (~45 GB), then the 4 km copy
   Rscript R/clip_eag_phenology.R                  # timing of annual grass growth: save the yearly zips by hand first (see the script)
   Rscript R/run_geo_layers.R test                  # land layers: the small ones and one land cover year first
   Rscript R/run_geo_layers.R                       # land cover, fuels, roads, terrain ... and the 4 km table
   Rscript R/run_raws_download.R 21202 2024 2024    # RAWS: one station-year first (needs FEMS key, below)
   Rscript R/run_raws_download.R                    # RAWS: all stations in the box, full record
   Rscript R/run_raws_download.R nfdrs              # RAWS NFDRS outputs (fuel models V, Y), same stations
   Rscript R/run_synoptic_download.R trial          # Synoptic non-RAWS stations: time and size first (needs token, below)
   Rscript R/run_synoptic_download.R                # Synoptic, all kept stations, full record
   Rscript R/check_synoptic.R                       # Synoptic completeness by station and year (results stay internal)
   Rscript R/check_raws.R                           # the same for RAWS, then one combined list of stations for normals
   Rscript R/check_wind.R                           # ERA5-Land and gridMET wind against RAWS, for the ERA5 page
   ```
   **FIRED (one manual download).** Save `fired_conus-ak_nov2001-march2021.zip` (240 MB, the first file) from
   <https://scholar.colorado.edu/concern/datasets/d504rm74m> into `<raw_dir>/fired/`, then run the line above.

   **WUI (one manual download).** Download `RDS-2015-0012-4.zip` (4.65 GB) in a browser from
   <https://www.fs.usda.gov/rds/archive/catalog/RDS-2015-0012-4>, put it in `<raw_dir>/wui/`, then run
   `Rscript R/run_geo_layers.R wui build`.

   **RAWS (FEMS API key).** The FEMS API needs a FEMS account with the API role and a key
   (FEMS > your account > Generate API Key; generating a new key invalidates the old one).
   This repo is public, so the key goes only in `~/.Renviron` on each machine, never in a
   project file:
   ```sh
   cat >> ~/.Renviron <<'KEY'
   FEMS_USER=your-fems-username
   FEMS_KEY=your-api-key
   KEY
   chmod 600 ~/.Renviron
   ```
   Restart R afterwards. `Rscript R/run_raws_download.R stations` lists the stations it will fetch.

   **FIRMS (map key).** Request a free key at <https://firms.modaps.eosdis.nasa.gov/api/map_key/> and add
   `FIRMS_MAP_KEY=your-key` to `~/.Renviron` the same way.

   **Synoptic (token).** Add `SYNOPTIC_TOKEN=your-token` (a token, not the API key) to `~/.Renviron` the same
   way. Synoptic's terms limit the data to internal use, so never publish the files.

   **ERA5 / ERA5-Land (CDS token) and URMA.** See `docs/era5_urma_download_plan.md`. ERA5 needs
   `install.packages("ecmwfr")`, a free Copernicus CDS account, the licence accepted on the CDS
   website, and the token in `~/.Renviron` as `ecmwfr_PAT=...`. URMA/RTMA needs no key.
   ```sh
   Rscript R/run_era5_download.R synoptic_sl 2024 2024 6   # one month first; then "core"
   Rscript R/run_urma_download.R 2024-06-15          # one local day first
   ```
5. Render the lab book: `quarto render` (or the Render button). The data catalog pages need the data, so the
   published site is rendered on nimbus: `tools/publish_site.sh` (see `docs/data_catalog.md`).
   Site: https://mcrimmins.github.io/sonoran-fire-climate/

## Where things run, and exploring in RStudio

[`docs/workflow.md`](docs/workflow.md) says which machine does what and how to set up the one for heavy analyses.
[`docs/walkthroughs.md`](docs/walkthroughs.md) lists short, optional scripts for exploring an analysis step by step.

## Layout

See `docs/conventions.md`. Data folders are not in git; raw data is shared on R-DAS.
