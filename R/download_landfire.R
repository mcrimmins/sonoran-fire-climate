# LANDFIRE existing vegetation type (EVT) and Scott & Burgan fuel model (FBFM40), 30 m, one version,
# clipped to the download box. Used as published, as a fixed map for grouping results.
#
# Source: https://landfire.gov/data/FullExtentDownloads, public domain. Zips for the lower 48 (3-4 GB each) are
# downloaded, clipped on their own pixels and deleted.
# Files, in datasets: landfire (raw): <version>_EVT.tif, <version>_FBFM40.tif and the attribute tables
# <version>_EVT.csv, <version>_FBFM40.csv that name the codes.
#
# Things to know:
# - Use one version only. Methods changed between versions, so differences between them are not all real change.
# - The map shows the land in its version year, after earlier fires. At an old fire it can show what grew back, not
#   what burned.
# - Fuel models can miss grass that comes and goes with the rains in the low desert. For year-to-year fuel use RAP
#   and RPMS.
#
# Usage:  source("R/download_landfire.R"); get_landfire()

source(here::here("R/geo_common.R"))

landfire_file <- function(product, ext = "tif", cfg = load_config()) {
  data_path("landfire", sprintf("%s_%s.%s", cfg$landfire$version, product, ext), cfg = cfg)
}

get_landfire <- function(cfg = load_config()) {
  lc <- cfg$landfire
  for (p in unlist(lc$products)) {
    out <- landfire_file(p, cfg = cfg); csv <- landfire_file(p, "csv", cfg)
    if (file.exists(out) && file.exists(csv)) next
    tmp <- data_path("landfire", "tmp", p, cfg = cfg)
    zip <- file.path(tmp, "landfire.zip")
    geo_download(gsub("{product}", p, gsub("{version}", lc$version, lc$url, fixed = TRUE), fixed = TRUE), zip)
    files <- geo_unzip(zip, "\\.(tif|csv)$", tmp)
    tif <- grep("\\.tif$", files, value = TRUE, ignore.case = TRUE)
    tab <- grep("\\.csv$", files, value = TRUE, ignore.case = TRUE)
    if (length(tif) != 1 || length(tab) != 1)
      stop("LANDFIRE ", p, " zip: expected one .tif and one .csv, found ", paste(basename(files), collapse = ", "))
    geo_clip(tif, out, cfg)
    file.copy(tab, csv, overwrite = TRUE)
    unlink(tmp, recursive = TRUE)
    geo_log("landfire", p, ": ", round(file.size(out) / 1e6), " MB")
  }
  write_data_readme(
    data_path("landfire", cfg = cfg), dataset = "LANDFIRE existing vegetation type and fire behavior fuel model (40)",
    source_url = "https://landfire.gov/data/FullExtentDownloads", version = lc$version,
    call = "R/download_landfire.R :: get_landfire()",
    notes = paste0("30 m codes as published, clipped to the download box on the native grid; the .csv files name the codes.\n",
                   "One version, used as a fixed map: don't compare versions to measure change. Shows the land after earlier ",
                   "fires, so at an old fire it may not be what burned."))
  invisible(TRUE)
}

# Class table: value, name, group. FBFM40 groups are the fuel type letters; EVT groups are EVT_PHYS.
landfire_classes <- function(product, cfg = load_config()) {
  d <- data.table::fread(landfire_file(product, "csv", cfg), encoding = "UTF-8")
  names(d) <- toupper(names(d))
  if (product == "FBFM40") {
    d <- d[, .(value = as.integer(VALUE), name = as.character(FBFM40))]
    nb <- c(NB1 = "urban", NB2 = "snow", NB3 = "farm", NB8 = "water", NB9 = "barren")
    d[, group := ifelse(name %in% names(nb), nb[name], tolower(substr(name, 1, 2)))]
  } else {
    d <- d[, .(value = as.integer(VALUE), name = EVT_NAME, group = EVT_PHYS)]
  }
  d[value > 0]
}
