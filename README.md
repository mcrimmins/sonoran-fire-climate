# sonoran-fire-climate

Code and lab book for the ABOR Fire in the Sonoran wildfire–climate component (Mike Crimmins, Matt Meko).

## First-time setup (R)

1. Open `sonoran-fire-climate.Rproj` in RStudio.
2. Install and initialize renv, then the core packages:
   ```r
   install.packages("renv")
   renv::init(bare = TRUE)
   install.packages(c("here", "config", "terra", "sf", "dplyr", "ncdf4", "ggplot2", "arrow", "quarto"))
   renv::snapshot()
   ```
3. Optional: create `config_local.yml` (not in git) to point at shared data, e.g.
   ```yaml
   default:
     raw_dir: "R:/sonoran-fire-climate/raw"
   ```
4. Download first datasets:
   ```r
   source("R/download_fpa_fod.R"); fod <- get_fpa_fod()
   source("R/download_prism_daily.R"); get_prism_year("ppt", 2024)   # test one year first
   source("R/download_gridmet_daily.R"); get_gridmet_year("erc", 2024)
   ```
   Long downloads run headless, e.g. in tmux on a server (both resume where they stopped):
   ```sh
   Rscript R/run_prism_download.R
   Rscript R/run_gridmet_download.R erc 2024 2024   # test one file first
   Rscript R/run_gridmet_download.R                 # all variables in config.yml, 1979-present
   Rscript R/run_raws_download.R 21202 2024 2024    # RAWS: one station-year first (needs FEMS key, below)
   Rscript R/run_raws_download.R                    # RAWS: all stations in the box, full record
   Rscript R/run_raws_download.R nfdrs              # RAWS NFDRS outputs (fuel models V, Y), same stations
   ```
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
5. Render the lab book: `quarto render` (or the Render button).

## Layout

See `docs/conventions.md`. Data folders are not in git; raw data is shared on R-DAS.
