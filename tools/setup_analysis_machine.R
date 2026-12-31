#!/usr/bin/env Rscript
# Set up a machine that runs heavy analyses (the ThinkStation) on the shared copy of the data. Run from the repo folder:
#
#   Rscript tools/setup_analysis_machine.R /path/to/share/sonoran-fire-climate     # install, write settings, check
#   Rscript tools/setup_analysis_machine.R check                                  # only check
#
# 1. Installs the R packages that are missing, into your own library (no sudo).
# 2. Writes config_local.yml, so that data_path("<key>") finds each dataset on the share. New results still go to the
#    local processed/ folder. Run it again when datasets have been added to the share; it keeps the old file as
#    config_local.yml.old.
# 3. Checks that R can find and open the data. It only reads the share.
#
# Layout of the share: large datasets at the top level (era5, modis_ndvi, ...) and a copy of the ThinkCentre's project
# folder in backup_thinkcentre/. See docs/workflow.md.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Give the project folder on the share, or the word check. See the top of this script.", call. = FALSE)
if (!file.exists("config.yml") || !file.exists("R/setup.R")) stop("Run this from the repo folder (cd ~/sonoran-fire-climate)", call. = FALSE)
marker <- "# Written by tools/setup_analysis_machine.R"

packages <- c("here", "config", "yaml", "terra", "sf", "ncdf4", "data.table", "dplyr", "tidyr", "ggplot2", "scales", "maps",
              "jsonlite", "httr", "curl", "R.utils", "knitr", "rmarkdown")

# Packages that don't load, each named with its error. Tried in a separate R process: a package that is loaded here while
# install.packages() replaces it breaks this session ("internal error 1 in R_decompress1").
cannot_load <- function(p) {
  code <- 'for (p in commandArgs(TRUE)) { e <- tryCatch({ loadNamespace(p); NULL }, error = conditionMessage); if (!is.null(e)) cat("NOLOAD", p, gsub("[[:space:]]+", " ", e), "\\n") }'
  f <- tempfile(fileext = ".R"); on.exit(unlink(f)); writeLines(code, f)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(f), p), stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) stop("Checking the packages crashed R. Send Claude the messages above.", call. = FALSE)
  out <- sub("^NOLOAD ", "", grep("^NOLOAD ", out, value = TRUE))
  stats::setNames(sub("^[^ ]+ ", "", out), sub(" .*", "", out))
}

# A library kept from an older R breaks loading ("undefined symbol"), and install.packages() counts its packages as present
check_library <- function() {
  lib <- .libPaths()[1]
  if (identical(lib, .Library)) return(invisible())
  p <- utils::installed.packages(lib.loc = lib)
  p <- p[dir.exists(file.path(lib, p[, "Package"], "libs")), , drop = FALSE]            # those with compiled code
  series <- function(v) sub("^(R )?([0-9]+[.][0-9]+).*", "\\2", v)       # Built is "4.6.1" or "R 4.6.1; ..."
  now <- series(as.character(getRversion()))
  old <- p[series(p[, "Built"]) != now, "Package"]
  if (length(old)) stop("R is ", getRversion(), ", but its library ", lib, " holds ", length(old), " packages built for another version (", paste(utils::head(old, 5), collapse = ", "),
    if (length(old) > 5) ", ...", ").\nNothing was installed. Use a library for this version: in ~/.Renviron set\n  R_LIBS_USER=~/R/%p-library/%v\nthen run  mkdir -p ~/R/", R.version$platform, "-library/", now, "  and this script again.", call. = FALSE)
}

install_missing <- function() {
  lib <- Sys.getenv("R_LIBS_USER")
  if (nzchar(lib)) { dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths())); Sys.setenv(R_LIBS_USER = lib) }
  check_library()
  absent <- names(cannot_load(packages))
  if (!length(absent)) { cat("Packages: all", length(packages), "are installed\n"); return(invisible()) }
  cat("Installing:", paste(absent, collapse = ", "), "\n")
  os <- if (file.exists("/etc/os-release")) readLines("/etc/os-release") else ""
  code <- sub("^VERSION_CODENAME=", "", grep("^VERSION_CODENAME=", os, value = TRUE))
  if (length(code) && any(grepl("^ID=ubuntu", os))) {
    # ready-built packages: Posit's server sends them only when R says which version it is
    options(repos = c(CRAN = paste0("https://packagemanager.posit.co/cran/__linux__/", code, "/latest")),
            HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
  } else options(repos = c(CRAN = "https://cloud.r-project.org"))
  utils::install.packages(absent, Ncpus = 4)
  still <- cannot_load(packages)
  if (length(still)) stop("Could not install or load: ", paste0("\n  ", names(still), ": ", still, collapse = ""), "\nSend Claude the messages above.", call. = FALSE)
}

has_files <- function(d) dir.exists(d) && length(setdiff(list.files(d), c("README.md", ".gitkeep"))) > 0

# Where each dataset is on the share. Processed datasets not there yet, or already made on this machine, stay local.
write_settings <- function(share) {
  share <- normalizePath(share, mustWork = FALSE)
  main <- file.path(share, "backup_thinkcentre")
  if (!dir.exists(file.path(main, "raw"))) stop("No backup_thinkcentre/raw in ", share, ". Is the share mounted, and has the copy got that far?", call. = FALSE)
  f <- "config_local.yml"
  if (file.exists(f) && !identical(readLines(f, n = 1), marker)) stop("config_local.yml was not written by this script, so it is left alone. Rename it and run this again.", call. = FALSE)
  sets <- yaml::read_yaml("config.yml")$default$datasets
  out <- list()
  for (k in names(sets)) {
    d <- sets[[k]]$dir; if (is.null(d)) d <- k
    if (identical(sets[[k]][["in"]], "processed")) {
      if (!has_files(file.path("processed", d)) && has_files(file.path(main, "processed", d))) out[[k]] <- list(dir = file.path(main, "processed", d))
    } else if (dir.exists(file.path(share, d))) out[[k]] <- list(dir = file.path(share, d))
  }
  if (file.exists(f)) file.copy(f, paste0(f, ".old"), overwrite = TRUE)
  writeLines(c(marker, "# Data are read from the share. A processed dataset not listed here is written to, and read from, the local processed/.",
               "# To rebuild a listed processed dataset on this machine, delete its line first, or the script will write to the share.",
               yaml::as.yaml(list(default = list(raw_dir = file.path(main, "raw"), datasets = out)))), f)
  cat("Settings: wrote config_local.yml with", length(out), "dataset folders\n")
}

# Read a little of one file, to prove that the drivers and permissions work
try_open <- function(f) {
  if (grepl("[.](tif|nc|grib|grb2?)$", f)) {
    r <- terra::rast(f)[[1]]
    v <- terra::values(terra::crop(r, terra::ext(r, cells = terra::cellFromRowCol(r, 1, seq_len(min(50, terra::ncol(r)))))))
    sprintf("%s x %s cells", terra::nrow(r), terra::ncol(r))
  } else if (grepl("[.](gpkg|geojson|shp)$", f)) {
    l <- sf::st_layers(f); sprintf("%s features", l$features[1])
  } else sprintf("%d columns", ncol(utils::read.csv(f, nrows = 5)))      # reads .csv.gz too
}

check <- function() {
  source("R/setup.R")
  cfg <- load_config()
  cat("\nR ", format(getRversion()), ", ", parallel::detectCores(), " threads\n", sep = "")
  rows <- lapply(names(cfg$datasets), function(k) {
    d <- data_path(k, cfg = cfg)
    where <- if (startsWith(d, paste0(here::here(), "/"))) "this machine" else "share"
    f <- list.files(d, recursive = TRUE, all.files = TRUE, full.names = TRUE)
    copying <- sum(grepl("^[.].+[.][A-Za-z0-9]{6}$", basename(f)))          # rsync's name for a file it is still writing
    f <- f[!grepl("^[.]|^README[.]md$", basename(f))]
    order_of <- c("tif", "nc", "grib", "grb", "grb2", "gpkg", "geojson", "shp", "csv", "gz")
    e <- match(tools::file_ext(f), order_of); e[grepl("[.]gz$", f) & !grepl("[.]csv[.]gz$", f)] <- NA
    e[grepl("log", basename(f))] <- NA
    pick <- if (all(is.na(e))) NULL else f[which.min(e)]
    opens <- if (is.null(pick)) "nothing to try" else tryCatch(suppressWarnings(try_open(pick)), error = function(x) paste("FAILED:", basename(pick), conditionMessage(x)))
    data.frame(dataset = k, files = length(f), where = where, opens = opens, copying = copying)
  })
  x <- do.call(rbind, rows)
  options(width = 200)
  print(x[x$files > 0, c("dataset", "files", "where", "opens")], right = FALSE, row.names = FALSE)
  probe <- file.path(cfg$processed_dir, ".write_test")
  dir.create(cfg$processed_dir, showWarnings = FALSE, recursive = TRUE)
  can_write <- suppressWarnings(file.create(probe)); unlink(probe)
  cat("\nNew results go to ", cfg$processed_dir, if (can_write) " (can write)" else " (CANNOT WRITE)", "\n", sep = "")
  bad <- grepl("^FAILED", x$opens)
  cat("Not here:", if (any(x$files == 0)) paste(x$dataset[x$files == 0], collapse = ", ") else "none", "\n")
  cat("Did not open:", if (any(bad)) paste(x$dataset[bad], collapse = ", ") else "none", "\n")
  if (any(x$copying > 0)) cat("Still being copied:", paste(x$dataset[x$copying > 0], collapse = ", "), "\n")
  cat(if (any(bad) || !can_write) "RESULT: something needs fixing, see above\n" else if (any(x$copying > 0)) "RESULT: settings work, but the copy to the share isn't finished\n" else "RESULT: ready\n")
}

if (args != "check") { install_missing(); write_settings(args) }
check()
