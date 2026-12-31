---
title: "Data catalog: how it works"
---

The [data catalog](../catalog/index.qmd) has one page per dataset: what it is, where it lives, what is on disk, sanity checks (coverage, missing days, duplicates, values outside plausible ranges, cross-variable consistency), and summary tables and maps. Pages are Quarto documents with the R code embedded (folded under "Code").

## Where data live: config, not code

Every dataset has a key in `config.yml` under `datasets:` with its folder:

```yaml
datasets:
  prism:   { dir: "prism_4km_daily" }                         # relative = under raw_dir
  era5:    { dir: "/mnt/seagate/sonoran-fire-climate/era5" }  # absolute = anywhere
  drought: { dir: "drought", in: processed }                  # under processed_dir
```

Download scripts and catalog pages both find data with `data_path("<key>")` (in `R/setup.R`). When data move, change `raw_dir` (the data root) or one dataset's `dir`, either in `config.yml` (shared default) or in `config_local.yml` (one machine, not in git). Nothing else changes. For ERA5, a null `dir` falls back to the older `era5: out_dir` setting.

## Boundaries

Every catalog map outlines the exploratory polygon (primary domain, solid black) and the official project boundary below 4000 ft (dashed orange) and below 3000 ft (dotted blue), and each page has a "By boundary" summary. The official layers come from `R/download_study_boundaries.R` (`get_study_boundaries()`); a boundary whose file isn't on the machine is left out, and every page shows a "Boundary files missing" warning naming it. The exploratory polygon (`Sonoran_Fire_Study_Area.gpkg`) is not downloaded by any script: copy it into the `datasets: study_area` folder on each machine. Helpers: `catalog_boundaries()`, `boundary_layers()`, `in_boundaries()`, `region_table()`, `plot_region_series()` in `R/catalog.R`.

## Cautions

What to watch out for in each dataset is kept in `docs/data_cautions.csv`, one row per caution. Each dataset's page shows its own rows, and [Cautions for every dataset](../catalog/cautions.qmd) shows them all, with the open ones first. When a check or an analysis turns up something new, add a row.

| Column | Meaning |
|---|---|
| `key` | The dataset's key in `docs/data_manifest.csv` |
| `topic` | One to three words, such as gaps or trends |
| `caution` | What is wrong or easy to misread, in plain words |
| `what_to_do` | How to use the data given that. Start with "Handled:" if our scripts already deal with it, or "Open:" if someone still has to |
| `basis` | `provider` = documented by the data provider or in a published paper; `found` = seen in our own checks or processing; `assumed` = our judgement, not verified |
| `source` | Link to the provider's page, or the script, check or pull request |
| `noted` | Date it was written down (YYYY-MM-DD) |

When an assumption is tested, change its `basis` and `source`. The `known_limitations` column of the manifest is only a one-line summary, shown when a dataset has no rows here yet.

The file is public: describe problems, never include raw values from data under restricted terms (Synoptic).

## Missing data

A page whose files aren't on the rendering machine shows a "Not available yet" note instead of failing, so the site still builds while downloads (e.g. ERA5) are running.

## Refreshing and publishing (on nimbus)

The data are only on nimbus, so pages are rendered there and the finished site is pushed to the `gh-pages` branch, which GitHub Pages serves at <https://mcrimmins.github.io/sonoran-fire-climate/>.

```sh
cd ~/sonoran-fire-climate     # wherever the repo is cloned on nimbus
git pull
tools/publish_site.sh
```

The script renders the site and publishes it. Catalog pages and the home page always re-run (`catalog/_metadata.yml` turns Quarto's "freeze" off for them), so they show the data on disk; analysis pages reuse their last results unless their code changed. Slow summaries are cached in `<processed_dir>/catalog_cache/` and redone only for files that changed, so after the first run a refresh takes minutes.

The ERA5 files are too large to read on every publish, so that page shows summaries made beforehand. After downloading new ERA5 months, run `Rscript R/run_era5_summary.R` first. It reads only new or changed months. The page's comparison of wind with RAWS stations comes from `Rscript R/check_wind.R`.

**One-time setup**

1. On nimbus: install Quarto (`sudo dpkg -i quarto-<version>-linux-amd64.deb` from <https://quarto.org/docs/download/>) and the extra R packages: `install.packages(c("rmarkdown", "knitr", "data.table", "R.utils", "tidyr", "scales", "maps"))`.
2. nimbus must be able to push to GitHub (the same credentials as any `git push`). The first run of the script creates the `gh-pages` branch.
3. On GitHub: repository **Settings > Pages > Build and deployment**: Source "Deploy from a branch", branch `gh-pages`, folder `/ (root)`. The site appears a minute or two after each publish.

The repository and the site are public. Pages show summaries only, and paths relative to the data root (never machine paths). Don't put raw data, credentials or station data under restricted terms on a page.

## Adding a dataset

1. Add a key and folder to `config.yml` under `datasets:` and have its download script use `data_path("<key>")`.
2. Add a row to `docs/data_manifest.csv` with the same `key` (several rows may share a key).
3. Add a row to `docs/data_themes.csv` with its theme and `key`. This groups the overview page; themes and datasets appear in the order of the file, and a dataset left out shows up under "Not grouped yet".
4. Add its cautions to `docs/data_cautions.csv` (see [Cautions](#cautions)).
5. Copy `catalog/_template.qmd` to `catalog/<key>.qmd`, fill in the checks, tables and maps, and add it to the "Data catalog" list in `_quarto.yml`, under the same theme.
6. Run `tools/publish_site.sh` on nimbus.

Helpers in `R/catalog.R`: `catalog_dataset()`, `catalog_header()`, `catalog_exit_if_missing()`, `catalog_cache()`, `map_raster()`, `base_layers()`, `in_study_area()`, and for daily gridded yearly files `grid_inventory()`, `summarise_grid_var()`, `grid_checks()`, `grid_climatology()`.
