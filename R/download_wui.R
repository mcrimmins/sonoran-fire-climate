# Wildland-urban interface (WUI) and housing density by census block, 1990, 2000, 2010 and 2020, for blocks in
# the download box.
#
# Source: Radeloff et al. (2023), 4th edition, Forest Service Research Data Archive,
#   https://doi.org/10.2737/RDS-2015-0012-4 (public; please cite).
# The archive has no stable direct address for the file, so download RDS-2015-0012-4.zip (4.65 GB) in a browser from
# that page, put it in datasets: wui (raw), and run get_wui(). It is checked against its published SHA-256.
# File: wui_blocks.gpkg. The zip is kept; delete it once the clipped file exists if space is short.
#
# WUI classes: intermix = houses among wildland vegetation (> 50 % of the block); interface = houses beside
# it (within 2.4 km of a large, densely vegetated area). Both need at least 6.17 houses per km2.
#
# Things to know:
# - "Wildland vegetation" here is forest, grassland and wetland classes of the NLCD of the time; check that desert scrub
#   counts as expected before leaning on the class for the low desert. Housing density has no such question.
# - 1990-2010 houses are assigned to 2020 blocks, not counted there. Desert blocks can be very large.
#
# Usage:  source("R/download_wui.R"); get_wui()

source(here::here("R/geo_common.R"))

wui_file <- function(cfg = load_config()) data_path("wui", "wui_blocks.gpkg", cfg = cfg)
wui_years <- c(1990, 2000, 2010, 2020)

get_wui <- function(cfg = load_config()) {
  out <- wui_file(cfg)
  if (file.exists(out)) return(invisible(out))
  zip <- data_path("wui", "RDS-2015-0012-4.zip", cfg = cfg)
  if (!file.exists(zip)) {
    geo_log("wui", "SKIPPED: download RDS-2015-0012-4.zip from ", cfg$wui$page, ", save it as ", zip, " and run again")
    return(invisible(NULL))
  }
  if (nzchar(Sys.which("sha256sum"))) {
    sum <- tolower(sub(" .*", "", system2("sha256sum", shQuote(zip), stdout = TRUE)))
    if (!identical(sum, cfg$wui$sha256)) stop("The WUI zip does not match the published checksum; download it again")
  }
  tmp <- data_path("wui", "tmp", cfg = cfg)
  geo_unzip(zip, "\\.gdb/", tmp)
  gdb <- list.files(tmp, "\\.gdb$", recursive = TRUE, include.dirs = TRUE, full.names = TRUE)
  lay <- sf::st_layers(gdb)
  layer <- lay$name[which.max(lay$features)]
  crs <- sf::st_crs(sf::st_read(gdb, query = sprintf('SELECT * FROM "%s" LIMIT 1', layer), quiet = TRUE))
  x <- sf::st_read(gdb, layer = layer, quiet = TRUE,
                   wkt_filter = sf::st_as_text(sf::st_as_sfc(sf::st_bbox(geo_box(crs, cfg)))))
  keep <- c("BLK20", "WATER20", "PUBFLAG", "BUFVEG", paste0("HU", wui_years), paste0("HUDEN", wui_years),
            paste0("WUIFLAG", wui_years), paste0("WUICLASS", wui_years))
  miss <- setdiff(keep, names(x))
  if (length(miss)) stop("WUI fields not found: ", paste(miss, collapse = ", "))
  x <- sf::st_make_valid(sf::st_zm(x[keep]))
  part <- sub("\\.gpkg$", ".part.gpkg", out)
  sf::st_write(x, part, layer = "wui_blocks", delete_dsn = TRUE, quiet = TRUE)
  file.rename(part, out)
  unlink(tmp, recursive = TRUE)
  geo_log("wui", nrow(x), " census blocks")
  write_data_readme(
    data_path("wui", cfg = cfg), dataset = "Wildland-urban interface and housing density by census block, 1990-2020 (4th ed.)",
    source_url = "https://doi.org/10.2737/RDS-2015-0012-4", version = "RDS-2015-0012-4 (2023)",
    call = "R/download_wui.R :: get_wui()",
    notes = paste0("wui_blocks.gpkg: 2020 census blocks touching the download box, with houses (HU), houses per km2 (HUDEN) and WUI ",
                   "class for each census. WUIFLAG 0 = not WUI, 1 = intermix, 2 = interface.\n",
                   "Cite Radeloff et al. (2023). US only."))
  invisible(out)
}
