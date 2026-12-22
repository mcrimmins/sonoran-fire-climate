# Helpers for the data catalog pages (catalog/*.qmd).
# Source at the top of a catalog page:  source(here::here("R/catalog.R"))
#
# Every page follows the same pattern:
#   ds <- catalog_dataset("prism")        # manifest row + folder + files found on this machine
#   catalog_header(ds)                    # (results: asis) description, status, cautions
#   catalog_exit_if_missing(ds)           # page ends here, with a note, if the data aren't here
#   ... checks, tables, maps ...
#
# Paths: every folder comes from data_path("<key>") (R/setup.R), i.e. config.yml "datasets:"
# plus config_local.yml. Pages show paths relative to the data root only, never the machine's
# full paths (the site is public).
#
# Slow summaries (reading every file) are cached in <processed_dir>/catalog_cache/ and redone
# only when the files they read change (name, size or modification time).

source(here::here("R/setup.R"))
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(dplyr)
  library(ggplot2)
})

cfg <- load_config()
theme_set(theme_minimal(base_size = 11))

# Datasets that share the page catalog/geo_layers.qmd
geo_keys <- c("nlcd", "landfire", "wui", "roads", "power_lines", "railroads", "terrain", "land_ownership", "geo_4km")

# ---- Manifest and files ---------------------------------------------------------

catalog_manifest <- function() {
  utils::read.csv(here::here("docs/data_manifest.csv"), stringsAsFactors = FALSE,
                  check.names = FALSE, na.strings = "")
}

# Theme of each dataset (docs/data_themes.csv: theme, key). Themes and the datasets in them are shown
# in file order; a dataset missing from the file goes last, under "Not grouped yet".
catalog_themes <- function() {
  x <- utils::read.csv(here::here("docs/data_themes.csv"), stringsAsFactors = FALSE)
  dup <- unique(x$key[duplicated(x$key)])
  if (length(dup)) stop("docs/data_themes.csv: listed more than once: ", paste(dup, collapse = ", "))
  keys <- unique(catalog_manifest()$key)
  unknown <- setdiff(x$key, keys)
  if (length(unknown)) warning("docs/data_themes.csv: no row in docs/data_manifest.csv for ", paste(unknown, collapse = ", "))
  rest <- setdiff(keys, x$key)
  if (length(rest)) x <- rbind(x, data.frame(theme = "Not grouped yet", key = rest))
  x[x$key %in% keys, , drop = FALSE]
}

# Catalog page (file name without .qmd) that describes a dataset; NA if it has no page yet.
catalog_page <- function(key) {
  page <- ifelse(key %in% geo_keys, "geo_layers", ifelse(key == "eag_phenology", "rcmap_eag", key))
  ifelse(file.exists(here::here("catalog", paste0(page, ".qmd"))), page, NA_character_)
}

# Cautions for every dataset, one row each (docs/data_cautions.csv; columns in docs/data_catalog.md).
# keys = dataset keys to keep, in that order (default: all, in manifest order).
caution_basis <- c(provider = "Provider", found = "Our checks", assumed = "Assumed")
catalog_cautions <- function(keys = NULL) {
  x <- utils::read.csv(here::here("docs/data_cautions.csv"), stringsAsFactors = FALSE,
                       na.strings = "", encoding = "UTF-8")
  bad <- setdiff(x$basis, names(caution_basis))
  if (length(bad)) stop("docs/data_cautions.csv: basis must be provider, found or assumed, not ", paste(bad, collapse = ", "))
  if (is.null(keys)) keys <- unique(c(catalog_manifest()$key, x$key))
  x <- x[x$key %in% keys, , drop = FALSE]
  x[order(match(x$key, keys)), , drop = FALSE]
}

# Cautions as a table for a page (knitr::kable). dataset = TRUE adds a column with the dataset's name.
cautions_table <- function(x, dataset = FALSE) {
  man <- catalog_manifest()
  url <- grepl("^https?://", x$source)
  out <- data.frame(Dataset = man$dataset[match(x$key, man$key)], Topic = x$topic, Caution = x$caution,
                    `What to do` = x$what_to_do, Basis = unname(caution_basis[x$basis]),
                    Source = ifelse(url, sub("^(\\S+)(.*)$", "[link](\\1)\\2", x$source), x$source),
                    check.names = FALSE)
  # several manifest rows can share a key (RAP, RPMS, ERA5, RAWS): show the key's short name for those
  many <- x$key %in% man$key[duplicated(man$key)]
  out$Dataset[many] <- toupper(x$key[many])
  out$Dataset <- ifelse(is.na(out$Dataset), x$key, out$Dataset)   # not in the manifest yet
  if (!dataset) out$Dataset <- NULL
  knitr::kable(out, row.names = FALSE)
}

# Files of one dataset on this machine. pattern = regex on file names; sub = subfolder.
# Download logs, READMEs and unfinished *.part files are left out.
ds_files <- function(key, pattern = NULL, sub = NULL, recursive = TRUE) {
  dir <- if (is.null(sub)) data_path(key) else data_path(key, sub)
  empty <- data.frame(path = character(), rel = character(), size = numeric(),
                      mtime = as.POSIXct(character()), stringsAsFactors = FALSE)
  if (!dir.exists(dir)) return(empty)
  f <- list.files(dir, pattern = pattern, recursive = recursive, full.names = TRUE)
  f <- f[!grepl("(\\.part(\\.nc)?$)|(^|/)(README\\.md|download_log\\.txt)$", f)]
  if (length(f) == 0) return(empty)
  info <- file.info(f)
  data.frame(path = f, rel = substring(f, nchar(data_path(key)) + 2),
             size = info$size, mtime = info$mtime, stringsAsFactors = FALSE)
}

# Manifest row, folder and file list for one dataset.
catalog_dataset <- function(key, pattern = NULL) {
  man <- catalog_manifest()
  row <- man[man$key == key, , drop = FALSE]
  if (nrow(row) == 0) warning("no row with key '", key, "' in docs/data_manifest.csv")
  files <- ds_files(key, pattern)
  list(key = key, row = row, dir = data_path(key), files = files,
       available = nrow(files) > 0)
}

fmt_size <- function(bytes) {
  bytes <- sum(bytes, na.rm = TRUE)
  u <- c("B", "KB", "MB", "GB", "TB"); i <- 1
  while (bytes >= 1024 && i < length(u)) { bytes <- bytes / 1024; i <- i + 1 }
  sprintf(if (i <= 2) "%.0f %s" else "%.1f %s", bytes, u[i])
}

# Folder shown on the page: relative to the data root, or "(own path, set in config)" when the
# dataset lives elsewhere (absolute dir), so machine paths never appear on the public site.
shown_dir <- function(key) {
  d <- normalizePath(data_path(key), winslash = "/", mustWork = FALSE)
  for (root in c(cfg$raw_dir, cfg$processed_dir, cfg$analysis_ready_dir)) {
    root <- normalizePath(root, winslash = "/", mustWork = FALSE)
    if (startsWith(d, paste0(root, "/"))) {
      nm <- c("raw", "processed", "analysis_ready")[match(root, normalizePath(
        c(cfg$raw_dir, cfg$processed_dir, cfg$analysis_ready_dir), winslash = "/", mustWork = FALSE))]
      return(paste0("<", nm, ">/", substring(d, nchar(root) + 2)))
    }
  }
  "(separate disk; path set in config)"
}

# Markdown block: what the dataset is, where it lives, what is on disk. Use with results: asis.
# A key with several manifest rows (e.g. RAWS weather and RAWS NFDRS) gets one table per row.
catalog_header <- function(ds) {
  rows <- ds$row
  if (nrow(rows) == 0) rows <- data.frame(dataset = ds$key)
  g <- function(r, col) if (col %in% names(r) && !is.na(r[[col]][1]) && nzchar(r[[col]][1])) r[[col]][1] else "–"
  cell <- function(x) gsub("\\|", "/", x)
  cautions <- catalog_cautions(ds$key)
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, , drop = FALSE]
    if (nrow(rows) > 1) cat("**", g(r, "dataset"), "**\n\n", sep = "")
    cat("| | |\n|---|---|\n")
    info <- c(Role = g(r, "role"), Source = g(r, "source_url"), Version = g(r, "version"),
              Period = g(r, "period"), Resolution = g(r, "resolution"), Status = g(r, "status"),
              # one-line summary, only until the dataset has rows in docs/data_cautions.csv
              if (nrow(cautions) == 0) c(`Known limitations` = g(r, "known_limitations")))
    for (n in names(info)) cat("| **", n, "** | ", cell(info[[n]]), " |\n", sep = "")
    cat("\n")
  }
  cat("**Folder:** `", shown_dir(ds$key), "` (config key `datasets: ", ds$key, "`)", sep = "")
  if (ds$available) {
    cat(". **On disk:** ", format(nrow(ds$files), big.mark = ","), " files, ", fmt_size(ds$files$size),
        "; newest file ", format(max(ds$files$mtime), "%Y-%m-%d"), ".", sep = "")
  }
  cat("\n\n")
  if (nrow(cautions) > 0) {
    cat("## Cautions\n\n")
    cat(cautions_table(cautions), sep = "\n")
    cat("\n\n*Basis: Provider = documented by the data provider or in a published paper; Our checks = seen in our own ",
        "checks or processing; Assumed = our judgement, not verified. [All datasets](cautions.qmd)*\n\n", sep = "")
  }
  boundary_notice()
  if (!ds$available) {
    cat("::: {.callout-warning}\n## Not available yet\n\nNo files were found for this dataset on the ",
        "machine that rendered this page (", format(Sys.Date()), "). Either it is still ",
        "downloading, or its folder in `config.yml` / `config_local.yml` (`datasets: ", ds$key,
        "`) points somewhere else. Checks, tables and maps appear here once the files are there.\n:::\n\n", sep = "")
  }
  invisible(ds)
}

# End the page (keeping what has been written so far) when the data aren't there.
catalog_exit_if_missing <- function(ds) {
  if (!ds$available) knitr::knit_exit()
  invisible(ds$available)
}

# Time stamps in the project's local time (Arizona, MST all year)
local_time <- function(t = Sys.time()) paste(format(t, "%Y-%m-%d %H:%M", tz = "America/Phoenix"), "MST")

# Rendered-on line for the page foot (results: asis)
catalog_footer <- function() {
  cat("\n\n---\n\n*Rendered ", local_time(), " from the data on the project server. ",
      "To refresh after new downloads, see [Data catalog: how it works](../docs/data_catalog.md).*\n", sep = "")
}

# Warning callout when boundary files are missing on the rendering machine (results: asis).
# Called by catalog_header(), so every page says so instead of silently drawing fewer outlines.
boundary_notice <- function() {
  want <- c(Exploratory = tryCatch(study_area_file("exploratory", cfg = cfg), error = function(e) NA),
            `Official <4000 ft` = tryCatch(official_boundary_file(4000, cfg), error = function(e) NA),
            `Official <3000 ft` = tryCatch(official_boundary_file(3000, cfg), error = function(e) NA))
  miss <- want[is.na(want) | !file.exists(want)]
  if (length(miss) == 0) return(invisible(NULL))
  cat("::: {.callout-warning}\n## Boundary files missing\n\nNot found in `", shown_dir("study_area"),
      "` on the machine that rendered this page: ",
      paste0(names(miss), " (`", basename(ifelse(is.na(miss), "?", miss)), "`)", collapse = ", "),
      ". Maps leave out these outlines and \"By boundary\" summaries leave out these areas",
      if ("Exploratory" %in% names(miss)) "; study-area summaries use the whole download box" else "",
      ". Official layers: `source(\"R/download_study_boundaries.R\"); get_study_boundaries()`. ",
      "Exploratory polygon: copy `", basename(want[["Exploratory"]]), "` into that folder.\n:::\n\n", sep = "")
}

# ---- Cache ------------------------------------------------------------------------

# Value of expr, reused while the files it reads are unchanged.
catalog_cache <- function(name, files, expr) {
  dir <- file.path(cfg$processed_dir, "catalog_cache")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, paste0(name, ".rds"))
  info <- file.info(files)
  sig <- paste(basename(files), info$size, as.numeric(info$mtime), collapse = "|")
  if (file.exists(f)) {
    old <- readRDS(f)
    if (identical(old$sig, sig)) return(old$value)
  }
  value <- force(expr)
  saveRDS(list(sig = sig, value = value), f)
  value
}

# ---- Study area and base map --------------------------------------------------------

# The configured study area (config.yml study_area:; see study_area_sf() in R/setup.R).
study_area <- function(...) study_area_sf(..., cfg = cfg)

# TRUE for each feature of x that falls in the study area (all TRUE if there is no study area).
# Done in CONUS Albers (planar GEOS), which tolerates the small self-intersections that
# spherical (s2) checks reject in lon/lat polygons.
in_study_area <- function(x, area = study_area()) {
  if (is.null(area)) return(rep(TRUE, nrow(x)))
  a <- sf::st_union(sf::st_make_valid(sf::st_transform(area, 5070)))
  lengths(sf::st_intersects(sf::st_transform(x, 5070), a)) > 0
}

bbox_sf <- function() {
  b <- cfg$bbox
  sf::st_as_sfc(sf::st_bbox(c(xmin = b$xmin, xmax = b$xmax, ymin = b$ymin, ymax = b$ymax),
                            crs = 4326))
}

# State outlines for maps, if the maps package is installed (optional)
state_lines <- function() {
  if (!requireNamespace("maps", quietly = TRUE)) return(NULL)
  sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)) |> sf::st_transform(4326)
}

# ---- Boundaries drawn and summarised on every page ----------------------------------
# Exploratory polygon (primary domain) and the official project boundary at both elevation
# cutoffs (config.yml study_area:). Missing files are skipped. Union of each, EPSG:5070.
.catalog_bnd <- new.env()
catalog_boundaries <- function() {
  if (!is.null(.catalog_bnd$b)) return(.catalog_bnd$b)
  get <- function(...) tryCatch(study_area_sf(..., fallback = FALSE, cfg = cfg), error = function(e) NULL)
  b <- list(Exploratory = get("exploratory"),
            `Official <4000 ft` = get("official", 4000),
            `Official <3000 ft` = get("official", 3000))
  b <- Filter(Negate(is.null), b)
  b <- lapply(b, function(a) sf::st_union(sf::st_geometry(a)))
  .catalog_bnd$b <- b
  b
}

# Boundary files on this machine (cache signatures change when a boundary file changes)
boundary_files <- function() {
  f <- c(study_area_file("exploratory", cfg = cfg),
         vapply(c(4000, 3000), function(k) tryCatch(study_area_file("official", k, cfg = cfg),
                                                    error = function(e) NA_character_), ""))
  f[!is.na(f) & file.exists(f)]
}

boundary_style <- list(colour = c(Exploratory = "black", `Official <4000 ft` = "#D55E00", `Official <3000 ft` = "#0072B2"),
                       linetype = c(Exploratory = "solid", `Official <4000 ft` = "dashed", `Official <3000 ft` = "dotted"))

# Boundaries as one sf (lon/lat) with a boundary column, for maps
boundaries_sf <- function() {
  b <- catalog_boundaries()
  if (length(b) == 0) return(NULL)
  sf::st_sf(boundary = factor(names(b), levels = names(b)), geometry = do.call(c, unname(b))) |>
    sf::st_transform(4326)
}

# Arizona as a polygon (EPSG:5070), from the maps package; NULL if maps is not installed
arizona_5070 <- function() {
  if (!requireNamespace("maps", quietly = TRUE)) return(NULL)
  az <- sf::st_as_sf(maps::map("state", "arizona", plot = FALSE, fill = TRUE))
  sf::st_union(sf::st_make_valid(sf::st_transform(az, 5070)))
}

# Line style of the boundary outlines on catalog maps (one place for every map):
# official <4000 ft solid black, official <3000 ft thin dotted grey, and the exploratory
# polygon dashed, drawn only outside Arizona (inside AZ the official layers cover it).
# Time series by boundary keep boundary_style$colour above.
boundary_map_style <- list(
  linetype  = c(`Official <4000 ft` = "solid", `Official <3000 ft` = "dotted", Exploratory = "dashed"),
  colour    = c(`Official <4000 ft` = "black", `Official <3000 ft` = "grey45", Exploratory = "black"),
  linewidth = c(`Official <4000 ft` = 0.6,     `Official <3000 ft` = 0.35,     Exploratory = 0.4))

# Boundary outlines as lines (lon/lat), one row per boundary, styled for maps. The exploratory
# outline is cut to the part outside Arizona (a 3 km margin hides slivers where it follows or crosses
# the coarse state line); if the maps package is missing it is drawn whole.
boundary_lines_sf <- function() {
  if (!is.null(.catalog_bnd$lines)) return(.catalog_bnd$lines)
  b <- catalog_boundaries()
  if (length(b) == 0) return(NULL)
  b <- b[intersect(names(boundary_map_style$linetype), names(b))]
  lines <- lapply(b, sf::st_boundary)
  label <- names(b)
  if ("Exploratory" %in% names(b)) {
    az <- arizona_5070()
    if (!is.null(az)) {
      out <- sf::st_difference(lines$Exploratory, sf::st_buffer(az, 3000))
      if (length(out) > 0 && !all(sf::st_is_empty(out))) {
        lines$Exploratory <- out
        label[names(b) == "Exploratory"] <- "Exploratory, outside AZ"
      } else {
        lines$Exploratory <- NULL
        label <- label[names(b) != "Exploratory"]
        b <- b[names(b) != "Exploratory"]
      }
    }
  }
  key <- names(b)
  out <- sf::st_sf(key = key, boundary = factor(label, levels = label),
                   geometry = do.call(c, unname(lines[key]))) |> sf::st_transform(4326)
  .catalog_bnd$lines <- out
  out
}

# Boundary outlines with a linetype legend, for any map. Add after the data layers.
boundary_layers <- function() {
  bd <- boundary_lines_sf()
  if (is.null(bd)) return(list())
  key <- bd$key
  lev <- levels(bd$boundary)
  # One layer per boundary, each with a single colour and width: vectors of them fail on faceted
  # maps, where the outlines are repeated in every panel.
  c(lapply(seq_len(nrow(bd)), function(i)
      geom_sf(data = bd[i, ], aes(linetype = boundary), colour = unname(boundary_map_style$colour[key[i]]),
              linewidth = unname(boundary_map_style$linewidth[key[i]]), fill = NA, inherit.aes = FALSE)),
    list(scale_linetype_manual(values = setNames(unname(boundary_map_style$linetype[key]), lev),
                               name = "Boundary", limits = lev,
                               guide = guide_legend(override.aes = list(
                                 colour = unname(boundary_map_style$colour[key]),
                                 linewidth = unname(boundary_map_style$linewidth[key]))))))
}

# TRUE/FALSE per feature of x for each boundary (data.frame, one column per boundary)
in_boundaries <- function(x) {
  b <- catalog_boundaries()
  xp <- sf::st_transform(x, 5070)
  as.data.frame(lapply(b, function(a) lengths(sf::st_intersects(xp, a)) > 0), check.names = FALSE)
}

# Map layers shared by every catalog map: states, study area outlines, bbox extent.
# Add after the data layers so the extent is kept. (area is ignored; kept for old calls.)
base_layers <- function(area = NULL) {
  b <- cfg$bbox
  st <- state_lines()
  c(list(if (!is.null(st)) geom_sf(data = st, fill = NA, colour = "grey55", linewidth = 0.3, inherit.aes = FALSE)),
    boundary_layers(),
    list(coord_sf(xlim = c(b$xmin, b$xmax), ylim = c(b$ymin, b$ymax), expand = FALSE),
         labs(x = NULL, y = NULL)))
}

# ggplot of a single-layer SpatRaster with the base layers.
map_raster <- function(r, title = NULL, fill_lab = NULL, palette = "viridis", direction = 1,
                       area = study_area()) {
  r <- terra::project(r, "EPSG:4326")
  df <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(df)[3] <- "value"
  ggplot(df) +
    geom_raster(aes(x, y, fill = value)) +
    scale_fill_viridis_c(option = palette, direction = direction, name = fill_lab) +
    base_layers(area) +
    labs(title = title)
}

# ---- Daily gridded datasets (PRISM, gridMET): one NetCDF per variable per year -----------

# Inventory: var, year, file for <dir>/<var>/*_<year>.nc
grid_inventory <- function(key, vars) {
  out <- lapply(vars, function(v) {
    f <- ds_files(key, pattern = "_[0-9]{4}\\.nc$", sub = v)
    if (nrow(f) == 0) return(NULL)
    data.frame(var = v, year = as.integer(sub(".*_([0-9]{4})\\.nc$", "\\1", f$path)),
               path = f$path, size = f$size, mtime = f$mtime, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(data.frame())
  out[order(out$var, out$year), ]
}

days_in_year <- function(y, start = NULL, end = NULL) {
  s <- as.Date(sprintf("%d-01-01", y)); e <- as.Date(sprintf("%d-12-31", y))
  if (!is.null(start)) s <- max(s, as.Date(start))
  if (!is.null(end)) e <- min(e, as.Date(end))
  as.integer(e - s) + 1L
}

layer_dates <- function(r, year) {
  d <- tryCatch(as.Date(terra::time(r)), error = function(e) rep(as.Date(NA), terra::nlyr(r)))
  if (all(is.na(d))) d <- as.Date(names(r), optional = TRUE)
  if (all(is.na(d))) d <- as.Date(sprintf("%d-01-01", year)) + seq_len(terra::nlyr(r)) - 1
  d
}

# Cell numbers of the study area on a raster's grid (whole raster if no study area).
area_cells <- function(r, area = study_area()) {
  if (is.null(area)) return(seq_len(terra::ncell(r)))
  v <- terra::vect(sf::st_transform(area, terra::crs(r)))
  terra::cells(r, v)[, "cell"] |> unique()
}

# Cell numbers of each boundary on a raster's grid (named list).
region_cells <- function(r) {
  lapply(catalog_boundaries(), function(a) {
    v <- terra::vect(sf::st_transform(sf::st_sf(geometry = a), terra::crs(r)))
    unique(terra::cells(r, v)[, "cell"])
  })
}

# One pass over a yearly file: daily study-area mean/min/max/NA share, daily means within each
# boundary, and an annual grid (sum for accumulations, mean otherwise) for climatology maps.
summarise_grid_year <- function(path, year, annual = c("mean", "sum"), cells = NULL, regions = list()) {
  annual <- match.arg(annual)
  r <- terra::rast(path)
  d <- layer_dates(r, year)
  if (is.null(cells)) cells <- area_cells(r)
  all_cells <- unique(c(cells, unlist(regions)))
  va <- as.matrix(terra::extract(r, all_cells))
  v <- va[match(cells, all_cells), , drop = FALSE]
  daily <- data.frame(
    date = d,
    mean = colMeans(v, na.rm = TRUE),
    min = suppressWarnings(apply(v, 2, min, na.rm = TRUE)),
    max = suppressWarnings(apply(v, 2, max, na.rm = TRUE)),
    na_share = colMeans(is.na(v)))
  by_region <- do.call(rbind, lapply(names(regions), function(nm)
    data.frame(date = d, region = nm,
               mean = colMeans(va[match(regions[[nm]], all_cells), , drop = FALSE], na.rm = TRUE))))
  ann <- terra::app(r, annual, na.rm = TRUE)
  list(daily = daily, by_region = by_region, annual = terra::values(ann, mat = FALSE),
       n_layers = terra::nlyr(r))
}

# Summaries for every file of one variable, cached. Returns list(daily, by_region (daily means
# within each boundary), annual (matrix cells x years), years, template, units, fun).
summarise_grid_var <- function(key, var, inv, annual = "mean") {
  sub <- inv[inv$var == var, ]
  catalog_cache(paste0(key, "_", var, "_v2"), c(sub$path, boundary_files()), {
    r0 <- terra::rast(sub$path[1])
    cells <- area_cells(r0)
    regions <- region_cells(r0)
    res <- lapply(seq_len(nrow(sub)), function(i) summarise_grid_year(sub$path[i], sub$year[i], annual, cells, regions))
    list(daily = do.call(rbind, lapply(seq_along(res), function(i) cbind(year = sub$year[i], res[[i]]$daily))),
         by_region = do.call(rbind, lapply(seq_along(res), function(i)
           if (!is.null(res[[i]]$by_region)) cbind(year = sub$year[i], res[[i]]$by_region))),
         region_cells = vapply(regions, length, 0L),
         annual = do.call(cbind, lapply(res, `[[`, "annual")),
         n_layers = vapply(res, `[[`, numeric(1), "n_layers"),
         years = sub$year,
         fun = annual,
         template = terra::wrap(terra::rast(r0, nlyrs = 1)),
         units = terra::units(r0)[1])
  })
}

# Annual value (total for sums, mean otherwise) per boundary and full year, for one variable.
# Monthly data: set s$full_n <- 12 on the summary (layers in a full year; 365 if not set).
region_annual <- function(s, var) {
  if (is.null(s$by_region) || nrow(s$by_region) == 0) return(NULL)
  s$by_region |> group_by(region, year) |>
    summarise(v = if (identical(s$fun, "sum")) sum(mean, na.rm = TRUE) else mean(mean, na.rm = TRUE),
              n = n(), .groups = "drop") |>
    filter(n >= (s$full_n %||% 365)) |> mutate(var = var, region = factor(region, levels = names(boundary_style$colour)))
}

# Table: normals-period mean of the annual value, one row per variable, one column per boundary.
region_table <- function(summ, years = unlist(cfg$catalog$climatology_years), digits = 2) {
  a <- bind_rows(lapply(names(summ), function(v) region_annual(summ[[v]], v)))
  if (nrow(a) == 0) return(NULL)
  inside <- a |> filter(year >= years[1], year <= years[2])
  if (nrow(inside) == 0) inside <- a
  yrs <- range(inside$year)
  tab <- inside |> group_by(var, region) |> summarise(v = signif(mean(v), 4), .groups = "drop") |>
    tidyr::pivot_wider(names_from = region, values_from = v) |>
    mutate(annual = vapply(var, function(v) if (identical(summ[[v]]$fun, "sum")) "total" else "mean", ""),
           .after = var)
  attr(tab, "years") <- yrs
  tab
}

# Annual series within each boundary, one facet per variable.
plot_region_series <- function(summ, ncol = 3) {
  a <- bind_rows(lapply(names(summ), function(v) region_annual(summ[[v]], v)))
  if (nrow(a) == 0) return(NULL)
  ggplot(a, aes(year, v, colour = region)) + geom_line() + geom_point(size = 0.7) +
    scale_colour_manual(values = boundary_style$colour, name = NULL) +
    facet_wrap(~var, scales = "free_y", ncol = ncol) + scale_x_continuous(breaks = year_breaks) +
    labs(x = NULL, y = NULL, title = "Annual value within each boundary (full years; totals for accumulations)") +
    theme(legend.position = "bottom")
}

# Coverage and range checks for one variable from its summary.
grid_checks <- function(s, var, bounds, start = NULL, end = NULL) {
  d <- s$daily
  lo <- bounds[[var]][1] %||% -Inf; hi <- bounds[[var]][2] %||% Inf
  per_year <- d |>
    group_by(year) |>
    summarise(days = n(),
              first = min(date), last = max(date),
              dup_dates = sum(duplicated(date)),
              all_na_days = sum(na_share >= 1),
              out_of_range_days = sum(min < lo | max > hi, na.rm = TRUE),
              min = suppressWarnings(min(min[is.finite(min)])),
              max = suppressWarnings(max(max[is.finite(max)])),
              .groups = "drop")
  per_year$expected <- vapply(per_year$year, function(y) days_in_year(y, start, if (y == max(per_year$year)) max(d$date) else NULL), 0L)
  per_year$missing_days <- pmax(per_year$expected - per_year$days, 0L)
  per_year$var <- var
  per_year
}

# Mean of annual grids over the normals years (or all years present), as a SpatRaster.
grid_climatology <- function(s, years = unlist(cfg$catalog$climatology_years), full_years_only = TRUE) {
  keep <- s$years >= years[1] & s$years <= years[2]
  if (full_years_only) keep <- keep & s$n_layers >= (s$full_n %||% 365)
  if (!any(keep)) keep <- s$n_layers >= (s$full_n %||% 365)
  if (!any(keep)) keep <- rep(TRUE, length(s$years))
  r <- terra::unwrap(s$template)
  terra::values(r) <- rowMeans(s$annual[, keep, drop = FALSE], na.rm = TRUE)
  attr(r, "years") <- range(s$years[keep])
  r
}

# Year x variable coverage heatmap: share of expected days present (1 = complete).
plot_coverage <- function(checks, title = "Days present / expected") {
  ggplot(checks, aes(year, var, fill = pmin(days / expected, 1))) +
    geom_tile(colour = "white") +
    scale_fill_viridis_c(limits = c(0, 1), name = "Share") +
    labs(x = NULL, y = NULL, title = title)
}

# Study-area mean seasonal cycle (by month) and annual series for one variable.
plot_monthly_cycle <- function(daily, ylab) {
  m <- daily |>
    mutate(month = as.integer(format(date, "%m"))) |>
    group_by(year, month) |> summarise(v = mean(mean, na.rm = TRUE), .groups = "drop")
  clim <- m |> group_by(month) |> summarise(v = mean(v, na.rm = TRUE), .groups = "drop")
  ggplot(m, aes(month, v, group = year)) +
    geom_line(colour = "grey75", linewidth = 0.3) +
    geom_line(data = clim, aes(group = 1), colour = "black", linewidth = 1) +
    scale_x_continuous(breaks = 1:12, labels = month.abb) +
    labs(x = NULL, y = ylab, subtitle = "Study-area mean by month; grey = single years, black = all-year mean")
}

plot_annual_series <- function(daily, fun = c("mean", "sum"), ylab, full_n = 365) {
  fun <- match.arg(fun)
  a <- daily |> group_by(year) |>
    summarise(v = if (fun == "sum") sum(mean, na.rm = TRUE) else mean(mean, na.rm = TRUE),
              n = n(), .groups = "drop")
  ggplot(a, aes(year, v)) +
    geom_line() + geom_point(aes(shape = n < full_n)) + scale_x_continuous(breaks = year_breaks) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("Full year", "Partial year"),
                       name = NULL) +
    labs(x = NULL, y = ylab, subtitle = paste("Study-area", if (fun == "sum") "annual total" else "annual mean"))
}

# Whole-year axis breaks (no 1995.25 labels when only a few years are on disk)
year_breaks <- function(l) { b <- unique(round(scales::breaks_pretty()(l))); b[b >= l[1] & b <= l[2]] }

# Compact table for knitr
kable_df <- function(df, ...) knitr::kable(df, format.args = list(big.mark = ","), ...)
