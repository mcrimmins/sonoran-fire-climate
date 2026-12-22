# One table that describes the land in every PRISM 4 km cell, and the same attributes for any set of points.
#
# build_geo_4km() writes to datasets: geo_4km (processed). `cell` is the cell number (terra, row by row from the
# top left) on the PRISM grid cropped to the download box, so the tables join to the PRISM files directly:
#   geo_4km.csv            one row per cell: every fixed layer
#   geo_4km.tif            the same columns as bands
#   nlcd_4km.csv           one row per cell and year: land cover shares
#   landfire_fbfm40_4km.csv, landfire_evt_4km.csv    share of each cell in every fuel model / vegetation type
#   nlcd_exclude_240m.tif  1 = farmland, developed land or water in any year (see below)
# build_fire_geo() writes fire_geo.csv: the same attributes at each FPA FOD fire, by FOD_ID.
#
# Shares are counts of 30 m pixels by their centres, 0-1. NLCD and LANDFIRE shares are of the mapped pixels, with
# nlcd_mapped / landfire_mapped giving how much of the cell is mapped (the Mexican side is not). Cells
# where nothing is mapped are NA. WUI, road, power line, railroad and ownership values are NA there too, because
# those layers stop at the border.

source(here::here("R/geo_common.R"))
for (f in c("nlcd", "landfire", "wui", "infrastructure", "terrain", "ownership")) source(here::here(sprintf("R/download_%s.R", f)))

# NLCD classes -> groups. Developed open space (21) is kept apart: in the desert it is often a road or a park.
nlcd_groups <- c(`11` = "water", `12` = "snow", `21` = "developed_open", `22` = "developed", `23` = "developed", `24` = "developed",
                 `31` = "barren", `41` = "forest", `42` = "forest", `43` = "forest", `52` = "shrub", `71` = "grass",
                 `81` = "pasture", `82` = "crops", `90` = "wetland", `95` = "wetland")

geo_out <- function(..., cfg = load_config()) data_path("geo_4km", ..., cfg = cfg)

# Shares by group from a tally: one row per cell, columns <prefix>_<group>, and <prefix>_mapped
geo_shares <- function(tal, codes, group, prefix, groups = sort(unique(group))) {
  tal <- copy(tal)[, g := group[match(value, codes)]]
  all <- tal[, .(all = sum(n), mapped = sum(n[!is.na(g)])), by = cell]
  w <- dcast(tal[!is.na(g)], cell ~ factor(g, levels = groups), value.var = "n", fun.aggregate = sum, fill = 0, drop = c(TRUE, FALSE))
  w <- all[w, on = "cell"]
  for (k in groups) set(w, j = k, value = round(w[[k]] / w$mapped, 4))
  w[, mapped := round(mapped / all, 4)][, all := NULL]
  setnames(w, c("mapped", groups), paste0(prefix, "_", c("mapped", groups)))
  w[]
}

build_nlcd_4km <- function(cfg = load_config()) {
  years <- nlcd_years_on_disk(cfg)
  if (!length(years)) return(NULL)
  f <- geo_out("nlcd_4km.csv", cfg = cfg)
  old <- if (file.exists(f)) fread(f) else NULL
  new <- lapply(setdiff(years, old$year), function(y) {
    geo_log("geo_4km", "NLCD ", y)
    s <- geo_shares(geo_tally(nlcd_file(y, cfg), cfg), as.integer(names(nlcd_groups)), unname(nlcd_groups), "nlcd", unique(nlcd_groups))
    cbind(year = y, s)
  })
  if (length(new)) {
    out <- rbindlist(c(list(old), new), use.names = TRUE)
    setorder(out, cell, year); setcolorder(out, c("cell", "year"))
    fwrite(out, f)
  }
  fread(f)
}

# 240 m screen for satellite products: 1 where at least half of the block is farmland (crops, pasture), developed (22-24)
# or water in any year on disk. Blocks changed at any time are dropped for the whole record, so the set of pixels
# never changes with time. For modis: exclude_mask in config.yml, and for farm burning in FIRMS.
build_nlcd_exclude <- function(cfg = load_config()) {
  years <- nlcd_years_on_disk(cfg)
  out <- geo_out("nlcd_exclude_240m.tif", cfg = cfg)
  if (!length(years) || (file.exists(out) && file.mtime(out) > max(file.mtime(nlcd_file(years, cfg))))) return(invisible())
  m <- NULL
  for (y in years) {
    r <- terra::rast(nlcd_file(y, cfg))
    x <- terra::aggregate(r %in% c(11, 22, 23, 24, 81, 82), 8, "mean", na.rm = TRUE) >= 0.5
    m <- if (is.null(m)) x else max(m, x)
  }
  terra::writeRaster(m, out, overwrite = TRUE, names = "exclude", datatype = "INT1U", gdal = geo_tif())
  geo_log("geo_4km", "Exclusion screen from ", length(years), " NLCD years")
}

build_landfire_4km <- function(cfg = load_config()) {
  res <- lapply(unlist(cfg$landfire$products), function(p) {
    if (!file.exists(landfire_file(p, cfg = cfg))) return(NULL)
    geo_log("geo_4km", "LANDFIRE ", p)
    cl <- landfire_classes(p, cfg)
    t <- geo_tally(landfire_file(p, cfg = cfg), cfg)
    unknown <- setdiff(t[value > 0, unique(value)], cl$value)
    if (length(unknown)) stop("LANDFIRE ", p, " codes missing from its table: ", paste(head(unknown), collapse = ", "))
    m <- t[value %in% cl$value][cl, on = "value", nomatch = 0]
    m[, share := round(n / sum(n), 4), by = cell]
    setorder(m, cell, -n)
    fwrite(m[, .(cell, value, name, group, share)], geo_out(sprintf("landfire_%s_4km.csv", tolower(p)), cfg = cfg))
    top <- m[, .(value = value[1], share = share[1]), by = cell]
    setnames(top, c("value", "share"), paste0(tolower(p), c("_main", "_main_share")))
    if (p == "FBFM40") {
      groups <- c("gr", "gs", "sh", "tu", "tl", "sb", "urban", "snow", "farm", "water", "barren")
      s <- geo_shares(t, cl$value, cl$group, "fuel", groups)
      setnames(s, "fuel_mapped", "landfire_mapped")
      merge(s, top, by = "cell")
    } else {
      ex <- m[, .(evt_exotic_herb = sum(share[group == "Exotic Herbaceous"])), by = cell]
      merge(top, ex, by = "cell")
    }
  })
  res <- Filter(Negate(is.null), res)
  if (length(res)) Reduce(function(a, b) merge(a, b, by = "cell", all = TRUE), res)
}

# Row number of the polygon under every 30 m pixel, rebuilt when the polygons change
geo_rows_file <- function(key, src, read, cfg) {
  f <- geo_out("cell_ids", paste0(key, "_rows_30m.tif"), cfg = cfg)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(f) || file.mtime(f) < file.mtime(src)) geo_burn_rows(read(), f, cfg)
  f
}

read_wui <- function(cfg = load_config()) sf::st_read(wui_file(cfg), quiet = TRUE)
read_ownership <- function(cfg = load_config()) sf::st_read(ownership_file(cfg), quiet = TRUE)

build_wui_4km <- function(cfg = load_config()) {
  if (!file.exists(wui_file(cfg))) return(NULL)
  geo_log("geo_4km", "WUI")
  x <- read_wui(cfg)
  t <- geo_tally(geo_rows_file("wui", wui_file(cfg), function() x, cfg), cfg)
  a <- as.data.table(sf::st_drop_geometry(x))[, value := .I]
  t <- merge(t[value > 0], a, by = "value")
  px <- 0.0009   # km2 per pixel
  out <- t[, .(wui_mapped_km2 = sum(n) * px), keyby = cell]
  for (y in wui_years) {
    fl <- paste0("WUIFLAG", y); hd <- paste0("HUDEN", y)
    s <- t[, .(intermix = round(sum(n[get(fl) == 1]) / sum(n), 4), interface = round(sum(n[get(fl) == 2]) / sum(n), 4),
               houses = round(sum(n * px * get(hd)) / (sum(n) * px), 2)), keyby = cell]
    setnames(s, c("cell", paste0("wui_intermix_", y), paste0("wui_interface_", y), paste0("houses_km2_", y)))
    out <- merge(out, s, by = "cell")
  }
  out[, wui_mapped_km2 := NULL][]
}

build_ownership_4km <- function(cfg = load_config()) {
  if (!file.exists(ownership_file(cfg))) return(NULL)
  geo_log("geo_4km", "Ownership")
  x <- read_ownership(cfg)
  t <- geo_tally(geo_rows_file("land_ownership", ownership_file(cfg), function() x, cfg), cfg)
  groups <- c("blm", "usfs", "nps", "fws", "usbr", "military", "other_federal", "tribal", "state", "local", "private")
  s <- geo_shares(t, seq_len(nrow(x)), x$owner_group, "own", groups)
  s[, own_mapped := NULL][]
}

# km of line per km2 of cell. Cells without any line are 0, not missing.
line_density <- function(x, group, groups, prefix, cfg) {
  k <- geo_line_km(x, group, groups, cfg)
  g <- geo_prism_grid(cfg)
  area <- terra::values(terra::cellSize(g, unit = "km"), mat = FALSE)
  out <- data.table(cell = seq_len(terra::ncell(g)))
  for (v in groups) {
    km <- k[group == v][match(out$cell, cell), km]
    out[, (paste0(prefix, v, "_km_km2")) := round(fcoalesce(km, 0) / area, 4)]
  }
  out
}

build_lines_4km <- function(cfg = load_config()) {
  res <- list()
  if (file.exists(infra_file("roads", cfg))) {
    geo_log("geo_4km", "Roads")
    x <- sf::st_read(infra_file("roads", cfg), quiet = TRUE)
    x <- x[!is.na(x$road_group), ]
    res$roads <- line_density(x, x$road_group, c("highway", "local", "track", "private"), "road_", cfg)
    res$roads[, road_all_km_km2 := round(road_highway_km_km2 + road_local_km_km2 + road_track_km_km2 + road_private_km_km2, 4)]
  }
  if (file.exists(infra_file("power_lines", cfg))) {
    x <- sf::st_read(infra_file("power_lines", cfg), quiet = TRUE)
    res$power <- line_density(x, rep("line", nrow(x)), "line", "power_", cfg)
  }
  if (file.exists(infra_file("railroads", cfg))) {
    x <- sf::st_read(infra_file("railroads", cfg), quiet = TRUE)
    x <- x[x$in_use, ]
    res$rail <- line_density(x, rep("line", nrow(x)), "line", "rail_", cfg)
  }
  if (length(res)) Reduce(function(a, b) merge(a, b, by = "cell"), res)
}

build_terrain_4km <- function(cfg = load_config()) {
  if (!file.exists(terrain_file("aspect", cfg))) return(NULL)
  geo_log("geo_4km", "Terrain")
  z <- terra::rast(terrain_file("elevation", cfg)); s <- terra::rast(terrain_file("slope", cfg)); a <- terra::rast(terrain_file("aspect", cfg))
  id <- geo_cell_ids(z, cfg)
  r <- list(id, z, s, a)
  for (x in r) terra::readStart(x)
  on.exit(for (x in r) terra::readStop(x))
  step <- floor(1e7 / terra::ncol(z))
  d <- rbindlist(lapply(seq(1, terra::nrow(z), by = step), function(row) {
    n <- min(step, terra::nrow(z) - row + 1)
    v <- setDT(lapply(r, function(x) terra::readValues(x, row, n)))
    setnames(v, c("cell", "z", "slope", "aspect"))
    v <- v[cell > 0 & !is.na(z)]
    # Aspect only counts where the ground slopes at least 5 degrees
    v[, steep := slope >= 5 & !is.na(aspect)]
    v[, .(n = .N, z = sum(z), lo = min(z), hi = max(z), slope = sum(slope, na.rm = TRUE), steep = sum(steep),
          north = sum(steep & (aspect >= 315 | aspect < 45)), south = sum(steep & aspect >= 135 & aspect < 225)), by = cell]
  }))
  d[, .(elev_mean_m = round(sum(z) / sum(n), 1), elev_min_m = round(min(lo), 1), elev_max_m = round(max(hi), 1),
        slope_mean_deg = round(sum(slope) / sum(n), 2), slope_over5_share = round(sum(steep) / sum(n), 4),
        north_facing_share = round(sum(north) / sum(n), 4), south_facing_share = round(sum(south) / sum(n), 4)), keyby = .(cell = as.integer(cell))]
}

build_geo_4km <- function(cfg = load_config()) {
  dir.create(geo_out(cfg = cfg), recursive = TRUE, showWarnings = FALSE)
  g <- geo_prism_grid(cfg)
  xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
  out <- data.table(cell = seq_len(terra::ncell(g)), lon = round(xy[, 1], 6), lat = round(xy[, 2], 6))
  nlcd <- build_nlcd_4km(cfg)
  build_nlcd_exclude(cfg)
  us <- nlcd[year == max(year)]$cell
  parts <- list(terrain = build_terrain_4km(cfg), landfire = build_landfire_4km(cfg), wui = build_wui_4km(cfg),
                ownership = build_ownership_4km(cfg), lines = build_lines_4km(cfg))
  # Layers that stop at the border: no value (not zero) where NLCD maps nothing
  if (length(us)) for (k in c("wui", "ownership", "lines")) if (!is.null(parts[[k]])) parts[[k]] <- parts[[k]][cell %in% us]
  for (p in Filter(Negate(is.null), parts)) out <- merge(out, p, by = "cell", all.x = TRUE)
  for (nm in c("exploratory", "official_4000", "official_3000")) {
    a <- if (nm == "exploratory") study_area_sf("exploratory", fallback = FALSE, cfg = cfg) else
      study_area_sf("official", as.integer(sub(".*_", "", nm)), fallback = FALSE, cfg = cfg)
    if (is.null(a)) next
    pt <- sf::st_transform(sf::st_as_sf(out[, .(lon, lat)], coords = 1:2, crs = 4269), 5070)
    out[, (paste0("in_", nm)) := lengths(sf::st_intersects(pt, sf::st_union(a))) > 0]
  }
  fwrite(out, geo_out("geo_4km.csv", cfg = cfg))
  v <- out[, setdiff(names(out), c("cell", "lon", "lat")), with = FALSE]
  r <- terra::rast(g, nlyrs = ncol(v)); names(r) <- names(v)
  terra::values(r) <- as.matrix(v[, lapply(.SD, as.numeric)])
  terra::writeRaster(r, geo_out("geo_4km.tif", cfg = cfg), overwrite = TRUE, datatype = "FLT4S", gdal = geo_tif())
  have <- names(Filter(Negate(is.null), parts))
  geo_log("geo_4km", nrow(out), " cells, ", ncol(v), " columns; layers: ", paste(c(if (length(us)) "nlcd", have), collapse = ", "))
  write_data_readme(
    geo_out(cfg = cfg), dataset = "Land cover, fuels, WUI, roads, power lines, railroads, terrain and ownership on the PRISM 4 km grid",
    source_url = "derived from the raw layers (see each folder's README)", version = paste("built from:", paste(c("nlcd", have), collapse = ", ")),
    call = "R/build_geo_4km.R :: build_geo_4km()",
    notes = paste0("cell = cell number on the PRISM grid cropped to the download box (row by row from the top left). Shares are 0-1; line ",
                   "densities are km per km2. fire_geo.csv holds the same attributes at each FPA FOD fire.\n",
                   "Column meanings: catalog/geo_layers.qmd."))
  invisible(out)
}

# ---- Attributes at points --------------------------------------------------------------------

# pts: sf points. year: one per point (or a single value). Returns a data.table in the order of pts. Works for fires and
# for any other points, such as random places without fires for comparison.
geo_at_points <- function(pts, year, cfg = load_config()) {
  n <- nrow(pts); year <- rep_len(as.integer(year), n)
  p5070 <- sf::st_transform(sf::st_geometry(pts), 5070)
  at <- function(file, crs_of = file) {
    r <- terra::rast(file)
    terra::extract(r, sf::st_coordinates(sf::st_transform(p5070, sf::st_crs(terra::crs(r)))))[, 1]
  }
  xy <- sf::st_coordinates(sf::st_transform(sf::st_geometry(pts), 4269))
  out <- data.table(cell = terra::cellFromXY(geo_prism_grid(cfg), xy))
  # Land cover of the year before, so that the fire itself is not in the map
  yrs <- nlcd_years_on_disk(cfg)
  if (length(yrs)) {
    use <- vapply(year - 1L, function(y) if (any(yrs <= y)) max(yrs[yrs <= y]) else NA_integer_, 1L)
    code <- rep(NA_integer_, n)
    for (y in unique(use[!is.na(use)])) {
      i <- which(use == y)
      r <- terra::rast(nlcd_file(y, cfg))
      code[i] <- as.integer(terra::extract(r, sf::st_coordinates(sf::st_transform(p5070[i], sf::st_crs(terra::crs(r)))))[, 1])
    }
    out[, `:=`(nlcd_year = use, nlcd = code, nlcd_group = unname(nlcd_groups[as.character(code)]))]
  }
  for (p in unlist(cfg$landfire$products)) if (file.exists(landfire_file(p, cfg = cfg))) {
    cl <- landfire_classes(p, cfg)
    k <- match(at(landfire_file(p, cfg = cfg)), cl$value)
    out[, (paste0(tolower(p), c("", "_group"))) := list(cl$name[k], cl$group[k])]
  }
  if (file.exists(wui_file(cfg))) {
    x <- read_wui(cfg)
    row <- at(geo_rows_file("wui", wui_file(cfg), function() x, cfg)); row[row %in% 0] <- NA
    cen <- pmin(2020, pmax(1990, 10 * (year %/% 10)))   # latest census up to the year
    pick <- function(stem) { m <- as.matrix(sf::st_drop_geometry(x)[paste0(stem, wui_years)]); m[cbind(row, match(cen, wui_years))] }
    out[, `:=`(wui_census = cen, wui = c("none", "intermix", "interface")[as.integer(pick("WUIFLAG")) + 1L],
               houses_km2 = round(as.numeric(pick("HUDEN")), 2))]
  }
  if (file.exists(ownership_file(cfg))) {
    x <- read_ownership(cfg)
    row <- at(geo_rows_file("land_ownership", ownership_file(cfg), function() x, cfg))
    out[, owner := x$owner_group[ifelse(row %in% 0, NA, row)]]
  }
  for (v in c("elevation", "slope", "aspect")) if (file.exists(terrain_file(v, cfg)))
    out[, (c(elevation = "elev_m", slope = "slope_deg", aspect = "aspect_deg")[[v]]) := round(at(terrain_file(v, cfg)), 1)]
  km_to <- function(l) {
    l <- sf::st_transform(sf::st_geometry(l), 5070)
    round(as.numeric(sf::st_distance(p5070, l[sf::st_nearest_feature(p5070, l)], by_element = TRUE)) / 1000, 3)
  }
  if (file.exists(infra_file("roads", cfg))) {
    x <- sf::st_read(infra_file("roads", cfg), quiet = TRUE)
    out[, `:=`(road_km = km_to(x[!is.na(x$road_group), ]), highway_km = km_to(x[x$road_group %in% "highway", ]))]
  }
  if (file.exists(infra_file("power_lines", cfg))) out[, power_line_km := km_to(sf::st_read(infra_file("power_lines", cfg), quiet = TRUE))]
  if (file.exists(infra_file("railroads", cfg))) {
    x <- sf::st_read(infra_file("railroads", cfg), quiet = TRUE)
    out[, railroad_km := km_to(x[x$in_use, ])]
  }
  out[]
}

# FPA FOD locations are good to about a mile, so the 30 m class or a short distance at one fire can be wrong. Use these
# for many fires together; for one fire look at the shares of its cell.
build_fire_geo <- function(cfg = load_config()) {
  f <- data_path("fpa_fod", "fpa_fod_studybox.gpkg", cfg = cfg)
  if (!file.exists(f)) { geo_log("geo_4km", "FPA FOD not on this machine: fire_geo.csv not built"); return(invisible()) }
  fod <- sf::st_read(f, quiet = TRUE)
  out <- cbind(data.table(FOD_ID = fod$FOD_ID, FIRE_YEAR = fod$FIRE_YEAR), geo_at_points(fod, fod$FIRE_YEAR, cfg))
  fwrite(out, geo_out("fire_geo.csv", cfg = cfg))
  geo_log("geo_4km", "Attributes at ", nrow(out), " fires")
  invisible(out)
}
