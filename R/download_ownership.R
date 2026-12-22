# Who manages the land: federal, tribal, state, local and private land in the download box, for summaries by
# agency.
#
# Source: BLM National Surface Management Agency (SMA) polygons, public, read from the BLM map service. Chosen over
# PAD-US because PAD-US has no polygons for tribal land here (its ownership layer returns one tribal parcel in the
# box), and SMA is one layer that covers everything.
# File, in datasets: land_ownership (raw): land_ownership.gpkg.
#
# "private" includes land the BLM lists as undetermined: in California and New Mexico private land is not
# separated from it.
#
# Usage:  source("R/download_ownership.R"); get_ownership()

source(here::here("R/geo_common.R"))

ownership_file <- function(cfg = load_config()) data_path("land_ownership", "land_ownership.gpkg", cfg = cfg)

# SMA agency codes -> the groups used in tables. Any other code is "other_federal".
owner_groups <- c(BLM = "blm", USFS = "usfs", NPS = "nps", FWS = "fws", USBR = "usbr", BIA = "tribal",
                  DOD = "military", ARMY = "military", USAF = "military", USMC = "military", NAVY = "military",
                  ST = "state", LG = "local", PVT = "private", UND = "private")

get_ownership <- function(cfg = load_config()) {
  out <- ownership_file(cfg)
  if (file.exists(out)) return(invisible(out))
  # Few but very large polygons: small pages, and outlines simplified by about 10 m (a third of a 30 m pixel),
  # because the service fails on the full detail
  x <- arcgis_features(cfg$land_ownership$url, fields = "OBJECTID,ADMIN_DEPT_CODE,ADMIN_AGENCY_CODE,ADMIN_UNIT_NAME,ADMIN_ST",
                       page = 10, simplify_deg = 1e-4, cfg = cfg)
  g <- unname(owner_groups[x$ADMIN_AGENCY_CODE])
  x$owner_group <- ifelse(is.na(g), "other_federal", g)
  x <- sf::st_make_valid(sf::st_transform(x, 5070))
  part <- sub("\\.gpkg$", ".part.gpkg", out)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  sf::st_write(x, part, layer = "land_ownership", delete_dsn = TRUE, quiet = TRUE)
  file.rename(part, out)
  geo_log("land_ownership", nrow(x), " polygons")
  write_data_readme(
    data_path("land_ownership", cfg = cfg), dataset = "BLM National Surface Management Agency polygons", source_url = cfg$land_ownership$url,
    version = "as served on the download date (the service gives no edit date)", call = "R/download_ownership.R :: get_ownership()",
    notes = "Outlines simplified by about 10 m. Agency codes as published plus owner_group (R/download_ownership.R). private includes land listed as undetermined.")
  invisible(out)
}
