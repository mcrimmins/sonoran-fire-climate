# The small data files behind the walkthroughs of the data sources (walkthroughs/data_*.R). The full data stay on the
# ThinkCentre; each walkthrough reads one file of a few MB with a slice of them.
#
#   d <- walkthrough_data("fire_records")                   # downloads the file the first time, then reads the copy on disk
#   d <- walkthrough_data("fire_records", refresh = TRUE)   # fetches it again after it has been remade
#
# Made and uploaded on the ThinkCentre with tools/share_walkthrough_data.sh (slices: R/build_walkthrough_data.R). They are
# public, attached to a release of the GitHub repository, so never add Synoptic data or anything else that can't be shared.

source(here::here("R/setup.R"))

walkthrough_url <- "https://github.com/mcrimmins/sonoran-fire-climate/releases/download/walkthrough-data"

walkthrough_data <- function(name, refresh = FALSE) {
  f <- data_path("walkthroughs", paste0(name, ".rds"))
  if (refresh || !file.exists(f)) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(f, ".part")
    old <- options(timeout = max(600, getOption("timeout"))); on.exit({ options(old); unlink(tmp) }, add = TRUE)
    ok <- tryCatch(utils::download.file(paste0(walkthrough_url, "/", name, ".rds"), tmp, mode = "wb", quiet = TRUE) == 0,
                   error = function(e) FALSE, warning = function(w) FALSE)
    # A damaged or partial file is not kept
    if (!ok || inherits(try(readRDS(tmp), silent = TRUE), "try-error")) {
      stop("Could not download ", name, ".rds. Check the internet connection. If this walkthrough is new, its data may not have been ",
           "made yet. On the ThinkCentre:\n  cd ~/sonoran-fire-climate && git pull && tools/share_walkthrough_data.sh ", name, call. = FALSE)
    }
    file.copy(tmp, f, overwrite = TRUE)
  }
  d <- readRDS(f)
  message(name, ": ", round(file.size(f) / 1e6, 1), " MB, made ", d$made, " from ", d$from)
  d
}
