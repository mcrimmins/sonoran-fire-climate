# USGS timing of exotic annual grass growth, 30 m, one map per year 2017-2025, clipped to the download box:
# week the growing season starts, peaks and ends, and its length. Used as published.
#
# Source: Benedict et al. (2026), https://doi.org/10.5066/P14BDGFR (public domain; please cite).
# USGS asks for a captcha before each file, so download them in a browser: ExoticAnnGrass_phenology_<year>.zip,
# 5.6-6.2 GB each. Put them in datasets: eag_phenology (raw) and run get_eag_phenology(). Any number of years works.
# Each zip is kept; delete it once its four clipped files exist.
#
# Files: eag_<metric>_<year>.tif, on the product's own pixels, values as published:
#   SOST  start of season, week of the year (-4 to 30; below 1 = the previous year)
#   MAXT  week of highest greenness (0 to 30)
#   EOST  end of season, week of the year (0 to 30)
#   DUR   length of the season, weeks (1 to 30)
#
# Things to know:
# - Only part of the study area is mapped: about 46% in 2025, 27% west of 114 W and 82% east of 111 W (measured on the
#   published preview map, so approximate).
# - It is modelled: typical error (RMSE) is 2.8 weeks for the start and 1.8 weeks for the end of season.
# - Winter-spring annuals only, and nothing after week 30 (late July).
#
# Usage:  Rscript R/clip_eag_phenology.R      or  source("R/clip_eag_phenology.R"); get_eag_phenology(2023)

source(here::here("R/geo_common.R"))

eag_pheno_range <- list(SOST = c(-4, 30), MAXT = c(0, 30), EOST = c(0, 30), DUR = c(1, 30))

eag_pheno_file <- function(metric, year, cfg = load_config())
  data_path("eag_phenology", sprintf("eag_%s_%d.tif", metric, year), cfg = cfg)

get_eag_phenology <- function(years = NULL, cfg = load_config()) {
  d <- data_path("eag_phenology", cfg = cfg)
  zips <- list.files(d, "^ExoticAnnGrass_phenology_[0-9]{4}\\.zip$", full.names = TRUE)
  have <- as.integer(sub(".*_([0-9]{4})\\.zip$", "\\1", zips))
  if (!is.null(years)) { zips <- zips[have %in% years]; have <- have[have %in% years] }
  if (length(zips) == 0) {
    geo_log("eag_phenology", "SKIPPED: download the yearly zips from https://doi.org/10.5066/P14BDGFR into ", d, " and run again")
    return(invisible(NULL))
  }
  for (i in seq_along(zips)) {
    todo <- Filter(function(m) !file.exists(eag_pheno_file(m, have[i], cfg)), names(eag_pheno_range))
    for (m in todo) {
      tmp <- data_path("eag_phenology", "tmp", paste0(have[i], "_", m), cfg = cfg)
      src <- geo_unzip(zips[i], paste0("(^|[^A-Za-z])", m, "([^A-Za-z].*)?\\.tif$"), tmp)
      if (length(src) != 1) stop("Expected one ", m, " map in ", basename(zips[i]), ", found ", length(src), call. = FALSE)
      out <- eag_pheno_file(m, have[i], cfg)
      clip <- file.path(tmp, "clip.tif")
      geo_clip(src, clip, cfg)
      r <- terra::rast(clip)
      v <- unlist(terra::global(r, "range", na.rm = TRUE))
      ok <- eag_pheno_range[[m]]
      # Also catches a "no data" code that the file doesn't declare
      if (any(is.na(v)) || v[1] < ok[1] || v[2] > ok[2])
        stop(m, " ", have[i], " has values ", v[1], " to ", v[2], ", expected ", ok[1], " to ", ok[2], call. = FALSE)
      if (!file.copy(clip, paste0(out, ".part")) || !file.rename(paste0(out, ".part"), out)) stop("Could not write ", out)
      unlink(tmp, recursive = TRUE)
      geo_log("eag_phenology", m, " ", have[i], ": ", round(file.size(out) / 1e6, 1), " MB, weeks ", v[1], " to ", v[2])
    }
  }
  write_data_readme(
    d, dataset = "Exotic annual grass phenology, western US, 30 m, 2017-2025",
    source_url = "https://doi.org/10.5066/P14BDGFR", version = "2026 release",
    call = "R/clip_eag_phenology.R :: get_eag_phenology()",
    notes = paste0("eag_<metric>_<year>.tif: SOST start, MAXT peak, EOST end (week of the year), DUR length (weeks), clipped to the ",
                   "download box. Zips downloaded by hand. Cite Benedict et al. (2026)."))
  invisible(TRUE)
}

if (sys.nframe() == 0L) get_eag_phenology()
