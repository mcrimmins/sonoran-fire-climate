# Common setup: load packages and project configuration.
# Source at the top of every script and Quarto document:  source(here::here("R/setup.R"))

suppressPackageStartupMessages({
  library(here)
  library(config)
})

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

# Fire year: Oct 1 - Sep 30 by default (fire year N starts Oct 1 of N-1).
fire_year <- function(date, start_month = load_config()$fire_year_start_month) {
  date <- as.Date(date)
  y <- as.integer(format(date, "%Y"))
  m <- as.integer(format(date, "%m"))
  if (start_month == 1) return(y)
  ifelse(m >= start_month, y + 1L, y)
}
