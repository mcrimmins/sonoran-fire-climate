# Roads, power transmission lines and railroads in the download box, for distance and density near
# human-caused fires. Each is one recent snapshot, not a history.
#
# Files (raw): datasets: roads        roads.gpkg         Census TIGER/Line, all roads, county files merged
#              datasets: power_lines  power_lines.gpkg   HIFLD transmission lines
#              datasets: railroads    railroads.gpkg     North American Rail Network (FRA / BTS)
#
# Things to know:
# - Roads: a single recent map doesn't show roads as they were in the 1990s. TIGER repeats a road once per name and
#   per county; geo_line_km() counts each stretch once.
# - Power lines: transmission lines only (about 69 kV and up). The smaller distribution lines along
#   streets and to rural houses, which also start fires, are not in any public layer. The government closed the HIFLD
#   Open site in 2025, so this is a public copy of the last release; there may be no further updates.
# - Railroads: abandoned, removed, out-of-service and ferry links are left out of the 4 km table.
#
# Usage:  source("R/download_infrastructure.R"); get_roads(); get_power_lines(); get_railroads()

source(here::here("R/geo_common.R"))

infra_file <- function(key, cfg = load_config()) data_path(key, paste0(key, ".gpkg"), cfg = cfg)

# TIGER road types used here (MTFCC). Left out: footpaths, stairs, bike and bridle paths, census-internal.
road_groups <- c(S1100 = "highway", S1200 = "highway", S1630 = "highway",
                 S1400 = "local", S1640 = "local", S1730 = "local", S1780 = "local",
                 S1500 = "track", S1740 = "private")

write_infra <- function(x, key, cfg) {
  out <- infra_file(key, cfg)
  part <- sub("\\.gpkg$", ".part.gpkg", out)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  sf::st_write(x, part, layer = key, delete_dsn = TRUE, quiet = TRUE)
  file.rename(part, out)
  geo_log(key, format(nrow(x), big.mark = ","), " features")
}

get_roads <- function(cfg = load_config()) {
  if (file.exists(infra_file("roads", cfg))) return(invisible(TRUE))
  y <- cfg$roads$year
  tmp <- data_path("roads", "tmp", cfg = cfg)
  tiger <- function(folder, file) {
    zip <- file.path(tmp, paste0(file, ".zip"))
    geo_download(sprintf("%s/TIGER%d/%s/%s.zip", cfg$roads$url, y, folder, file), zip)
    sf::st_read(paste0("/vsizip/", zip), quiet = TRUE)
  }
  county <- tiger("COUNTY", sprintf("tl_%d_us_county", y))
  county <- county[lengths(sf::st_intersects(sf::st_transform(county, 5070), geo_box(5070, cfg))) > 0, ]
  geo_log("roads", nrow(county), " counties touch the box")
  x <- do.call(rbind, lapply(county$GEOID, function(id) {
    r <- tiger("ROADS", sprintf("tl_%d_%s_roads", y, id))
    cbind(COUNTY = id, r[c("LINEARID", "FULLNAME", "RTTYP", "MTFCC")])
  }))
  x$road_group <- unname(road_groups[x$MTFCC])
  x <- x[lengths(sf::st_intersects(sf::st_transform(x, 5070), geo_box(5070, cfg))) > 0, ]
  write_infra(x, "roads", cfg)
  unlink(tmp, recursive = TRUE)
  write_data_readme(
    data_path("roads", cfg = cfg), dataset = "TIGER/Line all roads", source_url = "https://www2.census.gov/geo/tiger/",
    version = paste("TIGER/Line", y), call = "R/download_infrastructure.R :: get_roads()",
    notes = paste0("roads.gpkg: all roads of the counties touching the download box. road_group: highway (primary, secondary, ramps), ",
                   "local, track (four-wheel-drive), private (service roads on private or managed land); empty = paths, not used.\n",
                   "A road appears once per name and per county: don't add up lengths without removing repeats (geo_line_km() does)."))
  invisible(TRUE)
}

get_power_lines <- function(cfg = load_config()) {
  if (file.exists(infra_file("power_lines", cfg))) return(invisible(TRUE))
  x <- arcgis_features(cfg$power_lines$url, cfg = cfg)
  write_infra(x, "power_lines", cfg)
  write_data_readme(
    data_path("power_lines", cfg = cfg), dataset = "HIFLD electric power transmission lines",
    source_url = cfg$power_lines$url, version = paste("service data last edited", attr(x, "edited")),
    call = "R/download_infrastructure.R :: get_power_lines()",
    notes = paste0("Transmission lines only (about 69 kV and up); local distribution lines are not included. VOLTAGE below 0 = unknown.\n",
                   "HIFLD Open closed in 2025; this is a public copy of its last release."))
  invisible(TRUE)
}

get_railroads <- function(cfg = load_config()) {
  if (file.exists(infra_file("railroads", cfg))) return(invisible(TRUE))
  x <- arcgis_features(cfg$railroads$url, cfg = cfg)
  x$in_use <- !(x$NET %in% unlist(cfg$railroads$not_in_use))
  write_infra(x, "railroads", cfg)
  write_data_readme(
    data_path("railroads", cfg = cfg), dataset = "North American Rail Network lines (FRA, BTS National Transportation Atlas)",
    source_url = cfg$railroads$url, version = paste("service data last edited", attr(x, "edited")),
    call = "R/download_infrastructure.R :: get_railroads()",
    notes = paste0("in_use = FALSE for line types (NET) ", paste(unlist(cfg$railroads$not_in_use), collapse = ", "),
                   ": abandoned, removed, turned into trails, out of service, ferry."))
  invisible(TRUE)
}
