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
   ```
5. Render the lab book: `quarto render` (or the Render button).

## Layout

See `docs/conventions.md`. Data folders are not in git; raw data is shared on R-DAS.
