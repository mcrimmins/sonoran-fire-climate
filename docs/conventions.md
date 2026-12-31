---
title: "Conventions"
---

- **Folders.** `raw/` untouched downloads (one folder per dataset, each with a README); `processed/` clipped, quality-controlled, on the common grid; `analysis_ready/` versioned core products; `outputs/` dated figures and tables.
- **Analyses read only from `processed/` or `analysis_ready/`.** Download scripts in `R/download_*.R` are the only code that writes to `raw/`.
- **Paths** come from `config.yml`: `raw_dir` is the data root and each dataset's folder is set under `datasets:` and read with `data_path("<key>")`; machine-specific paths (for example the R-DAS mount) go in `config_local.yml`, which is not in git.
- **File formats** readable from R, Python and MATLAB: GeoTIFF/COG or NetCDF for grids, Parquet or CSV for tables, GeoPackage for vectors.
- **Grid:** PRISM 4 km (EPSG:4269, NAD83 lon/lat) is the reference grid.
- **Dates:** ISO 8601 (YYYY-MM-DD). PRISM day ends at 1200 UTC on the stated date.
- **Seasons and fire year** are defined once, in `seasons.yml`. Use `season_of()` and `season_windows()` (`R/seasons.R`) and `fire_year()` (`R/setup.R`), or the daily table `processed/seasons/season_calendar_<version>.csv` from other languages. Never write season dates into an analysis. Name the version used.
- **Every dataset** gets a key in `config.yml` (`datasets:`), a row in `docs/data_manifest.csv`, a theme in `docs/data_themes.csv`, its cautions in `docs/data_cautions.csv`, and a page in the [data catalog](data_catalog.md).
- **Every decision** goes in `docs/decision_log.md`. A definition or threshold that results rest on also gets a row in `docs/working_choices.md`.
- **Analysis documents** are numbered (`analyses/01_...qmd`) and start with the question, data versions used, and the decision they inform.
- **Where things run:** see the [workflow](workflow.md). Heavy steps write compact results to `processed/`, and pages read only those.
- **Walkthroughs** are optional R scripts for exploring an analysis on a small slice of data ([list](walkthroughs.md)). A new analysis gets a row in that list. The script can come later, and nothing waits for it.
- **Last updated dates.** Each analysis page has a `date-modified` in its header, shown at the top of the page and beside its title in the sidebar. Change it when the page is really revisited: new or changed results, methods, settings or conclusions. Leave it for typos, links and relabeling. Re-running or publishing the site doesn't change it; that date is shown separately as "Results re-run".
