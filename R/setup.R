# Common setup: load packages and project configuration.
# Source at the top of every script and Quarto document:  source(here::here("R/setup.R"))

suppressPackageStartupMessages(library(here))
# config is called as config::get() and never attached: its get() and merge() would hide base R's.
if (!requireNamespace("config", quietly = TRUE)) stop("Install the 'config' package first")

# Merge config.yml with an optional, untracked config_local.yml (machine-specific paths).
load_config <- function() {
  cfg <- config::get(file = here::here("config.yml"))
  local_file <- here::here("config_local.yml")
  if (file.exists(local_file)) {
    local <- config::get(file = local_file)
    cfg <- utils::modifyList(cfg, local)
  }
  # Resolve relative paths against the project root
  for (k in c("raw_dir", "processed_dir", "analysis_ready_dir", "outputs_dir")) {
    p <- cfg[[k]]
    if (!grepl("^([A-Za-z]:|/|\\\\)", p)) cfg[[k]] <- here::here(p)
  }
  cfg
}

# Path helpers
raw_path <- function(...) file.path(load_config()$raw_dir, ...)
processed_path <- function(...) file.path(load_config()$processed_dir, ...)
ready_path <- function(...) file.path(load_config()$analysis_ready_dir, ...)
outputs_path <- function(...) file.path(load_config()$outputs_dir, ...)

is_abs_path <- function(p) grepl("^([A-Za-z]:|/|\\\\|~)", p)

# Folder of one dataset, from config.yml "datasets:" (overridable in config_local.yml).
#   data_path("prism", "ppt")  ->  <raw_dir>/prism_4km_daily/ppt
# dir is relative to raw_dir (or to processed_dir / analysis_ready_dir with in: processed /
# analysis_ready) unless absolute. A key missing from config falls back to <raw_dir>/<key>.
# ERA5: dir null -> era5: out_dir if set -> <raw_dir>/era5.
data_path <- function(key, ..., cfg = load_config()) {
  ds <- cfg$datasets[[key]] %||% list()
  dir <- ds$dir
  if (identical(key, "era5") && (is.null(dir) || !nzchar(dir))) dir <- cfg$era5$out_dir
  if (is.null(dir) || !nzchar(dir)) dir <- key
  if (!is_abs_path(dir)) {
    root <- switch(ds[["in"]] %||% "raw",
                   raw = cfg$raw_dir, processed = cfg$processed_dir,
                   analysis_ready = cfg$analysis_ready_dir,
                   stop("datasets: ", key, ": 'in' must be raw, processed or analysis_ready"))
    dir <- file.path(root, dir)
  }
  file.path(path.expand(dir), ...)
}

# ---- Study area -----------------------------------------------------------------
# Primary analysis domain = exploratory polygon (config.yml study_area: boundary). The
# official project boundaries refine analyses: subset or mask results with
# study_area_sf("official", 3000) / study_area_sf("official", 4000).
# Files live in data_path("study_area"):
#   official:    EPA_eco_l3_Sonoran_minus<cutoff>plus.geojson  (R/download_study_boundaries.R)
#   exploratory: study_area: exploratory_file (Brown & Lowe, AZ + CA)
#
#   study_area_file()                         # the configured one
#   study_area_file("official", cutoff = 3000)
#   study_area_file("exploratory")
official_boundary_file <- function(cutoff, cfg = load_config()) {
  url <- cfg$study_area$official_layers[[as.character(cutoff)]]
  if (is.null(url)) stop("study_area: no official layer for elevation_cutoff_ft = ", cutoff,
                         " (config.yml study_area: official_layers)")
  svc <- sub(".*/services/([^/]+)/FeatureServer.*", "\\1", url)
  data_path("study_area", paste0(svc, ".geojson"), cfg = cfg)
}

study_area_file <- function(boundary = NULL, cutoff = NULL, cfg = load_config()) {
  sa <- cfg$study_area %||% list()
  boundary <- boundary %||% sa$boundary %||% "exploratory"
  cutoff <- cutoff %||% sa$elevation_cutoff_ft %||% 4000
  switch(boundary,
         official = official_boundary_file(cutoff, cfg),
         exploratory = data_path("study_area", sa$exploratory_file %||% "Sonoran_Fire_Study_Area.gpkg",
                                 cfg = cfg),
         stop("study_area: boundary must be 'official' or 'exploratory', not '", boundary, "'"))
}

# Study-area polygon as sf (made valid, EPSG:5070), or NULL if its file is not on this machine.
# If the configured official layer has not been downloaded yet, falls back to the
# exploratory polygon with a warning (run R/download_study_boundaries.R).
study_area_sf <- function(boundary = NULL, cutoff = NULL, fallback = TRUE, cfg = load_config()) {
  f <- study_area_file(boundary, cutoff, cfg)
  if (!file.exists(f) && fallback && !identical(boundary, "exploratory")) {
    alt <- study_area_file("exploratory", cfg = cfg)
    if (file.exists(alt)) {
      warning("Study area ", basename(f), " not found; using the exploratory polygon. ",
              "Run source(\"R/download_study_boundaries.R\"); get_study_boundaries()", call. = FALSE)
      f <- alt
    }
  }
  if (!file.exists(f)) return(NULL)
  # Made valid in CONUS Albers (EPSG:5070, planar GEOS): s2 rejects small self-intersections
  # in lon/lat polygons. Returned in 5070; transform for maps.
  a <- sf::st_make_valid(sf::st_transform(sf::st_read(f, quiet = TRUE), 5070))
  attr(a, "source_file") <- basename(f)
  a
}

# Where a fire lies, from the share of its acres inside the study area: desert (almost all inside), crossing (at
# least min_share on both sides) or edge (almost all outside). min_share: config.yml crossing_fires.
crossing_group <- function(share_inside, min_share = load_config()$crossing_fires$min_share) {
  factor(ifelse(share_inside >= 1 - min_share, "desert", ifelse(share_inside >= min_share, "crossing", "edge")),
         levels = c("desert", "crossing", "edge"))
}

# Write a README next to downloaded data recording where it came from.
write_data_readme <- function(dir, dataset, source_url, version, notes = "", call = "") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  txt <- c(
    paste0("# ", dataset),
    "",
    paste0("- Source: ", source_url),
    paste0("- Version: ", version),
    paste0("- Downloaded: ", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    paste0("- Downloaded by: ", Sys.info()[["user"]]),
    paste0("- Script/call: ", call),
    "",
    notes
  )
  writeLines(txt, file.path(dir, "README.md"))
}

# Fire year, named for the year it ends in. Its start (MM-DD) is fire_year_start in the active version of
# seasons.yml: with "10-01", fire year N runs from Oct 1 of N-1 to Sep 30 of N.
fire_year <- function(date, start = NULL) {
  if (is.null(start)) {
    s <- yaml::read_yaml(here::here("seasons.yml"))
    start <- s$versions[[s$active]]$fire_year_start
  }
  date <- as.Date(date)
  y <- as.integer(format(date, "%Y"))
  if (start == "01-01") return(y)
  y + as.integer(format(date, "%m-%d") >= start)
}

# ---- Notifications (ntfy.sh) -------------------------------------------------
# Sends a push notification if NTFY_TOPIC is set. Keep the topic out of git:
# put it in ~/.Renviron (this repo is public), e.g.
#   NTFY_TOPIC=my-secret-topic-name
#   NTFY_SERVER=https://ntfy.sh        # optional, default ntfy.sh
#   NTFY_TOKEN=tk_...                  # optional, for protected topics
# priority: "min", "low", "default", "high", "urgent"
#
# ntfy.sh limits free use to roughly 250 messages per day per IP address; past that it answers
# HTTP 429 and drops messages. So: scripts only alert on start, finish, failures and a few
# milestones; each R session sends at most notify$max_per_run (config.yml) messages, except
# important = TRUE ones (start, finish, errors); and after a 429 the session stops trying.
# Returns TRUE only if ntfy accepted the message (HTTP 2xx).
.notify_state <- new.env()

notify <- function(message, title = "sonoran-fire-climate", priority = "default", tags = NULL,
                   important = priority %in% c("high", "urgent")) {
  topic <- Sys.getenv("NTFY_TOPIC")
  if (!nzchar(topic)) return(invisible(FALSE))
  if (isTRUE(.notify_state$rate_limited)) return(invisible(FALSE))
  max_n <- tryCatch(load_config()$notify$max_per_run, error = function(e) NULL) %||% 40
  n <- .notify_state$n %||% 0
  if (!important && n >= max_n) {
    if (!isTRUE(.notify_state$cap_warned)) {
      warning("ntfy: reached ", max_n, " notifications this run; sending only important ones now",
              call. = FALSE)
      .notify_state$cap_warned <- TRUE
    }
    return(invisible(FALSE))
  }
  server <- Sys.getenv("NTFY_SERVER", "https://ntfy.sh")
  args <- c("-s", "-m", "20", "-o", "/dev/null", "-w", shQuote("%{http_code}"),
            "-H", shQuote(paste0("Title: ", title)),
            "-H", shQuote(paste0("Priority: ", priority)))
  if (!is.null(tags)) args <- c(args, "-H", shQuote(paste0("Tags: ", paste(tags, collapse = ","))))
  token <- Sys.getenv("NTFY_TOKEN")
  if (nzchar(token)) args <- c(args, "-H", shQuote(paste0("Authorization: Bearer ", token)))
  args <- c(args, "-d", shQuote(message), shQuote(paste0(sub("/$", "", server), "/", topic)))
  code <- tryCatch(suppressWarnings(system2("curl", args, stdout = TRUE, stderr = FALSE)),
                   error = function(e) "")
  code <- suppressWarnings(as.integer(tail(code, 1)))
  if (length(code) == 0 || is.na(code)) code <- 0L
  .notify_state$n <- n + 1
  if (code == 429) {
    .notify_state$rate_limited <- TRUE
    warning("ntfy: HTTP 429, message limit reached (ntfy.sh allows ~250/day per IP). ",
            "No more notifications this run.", call. = FALSE)
  } else if (code < 200 || code >= 300) {
    warning("ntfy: notification not delivered (HTTP ", code, "; 0 = no connection)", call. = FALSE)
  }
  invisible(code >= 200 && code < 300)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
