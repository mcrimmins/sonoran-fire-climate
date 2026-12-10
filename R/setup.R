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

# ---- Notifications (ntfy.sh) -------------------------------------------------
# Sends a push notification if NTFY_TOPIC is set. Keep the topic out of git:
# put it in ~/.Renviron (this repo is public), e.g.
#   NTFY_TOPIC=my-secret-topic-name
#   NTFY_SERVER=https://ntfy.sh        # optional, default ntfy.sh
#   NTFY_TOKEN=tk_...                  # optional, for protected topics
# priority: "min", "low", "default", "high", "urgent"
notify <- function(message, title = "sonoran-fire-climate", priority = "default", tags = NULL) {
  topic <- Sys.getenv("NTFY_TOPIC")
  if (!nzchar(topic)) return(invisible(FALSE))
  server <- Sys.getenv("NTFY_SERVER", "https://ntfy.sh")
  args <- c("-s", "-m", "20",
            "-H", shQuote(paste0("Title: ", title)),
            "-H", shQuote(paste0("Priority: ", priority)))
  if (!is.null(tags)) args <- c(args, "-H", shQuote(paste0("Tags: ", paste(tags, collapse = ","))))
  token <- Sys.getenv("NTFY_TOKEN")
  if (nzchar(token)) args <- c(args, "-H", shQuote(paste0("Authorization: Bearer ", token)))
  args <- c(args, "-d", shQuote(message), shQuote(paste0(sub("/$", "", server), "/", topic)))
  ok <- tryCatch(system2("curl", args, stdout = FALSE, stderr = FALSE) == 0,
                 error = function(e) FALSE)
  invisible(ok)
}
