# Show when each analysis page was last updated, beside its title in the site's sidebar.
# Quarto runs this after every render (_quarto.yml, post-render). The date is the page's
# date-modified, set by hand when the page is revisited (docs/conventions.md). Base R only.
# A problem here only warns, so it never stops the site from being published.

page_date <- function(qmd) {
  x <- readLines(qmd, warn = FALSE, encoding = "UTF-8")
  end <- which(x == "---")[2]
  x <- grep("^date-modified:", x[seq_len(end)], value = TRUE)
  d <- if (length(x)) regmatches(x[1], regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", x[1])) else character()
  if (!length(d)) { warning(qmd, " has no date-modified (YYYY-MM-DD)", call. = FALSE); return(NA_character_) }
  d <- as.Date(d)
  paste0(month.abb[as.integer(format(d, "%m"))], " ", as.integer(format(d, "%d")), ", ", format(d, "%Y"))
}

add_dates <- function(site, dates) {
  for (f in list.files(site, "[.]html$", recursive = TRUE, full.names = TRUE)) {
    txt <- readChar(f, file.size(f), useBytes = TRUE)
    new <- txt
    for (page in names(dates)) {
      # The sidebar link to this page, up to the end of its title; skipped if a date is already there
      pat <- paste0("(<a href=\"[^\"]*", page, "[.]html\" class=\"sidebar-item-text[^>]*>\\s*",
                    "<span class=\"menu-text\">[^<]*)(</span>)")
      tag <- paste0("<br><small class=\"text-muted\">Updated ", dates[[page]], "</small>")
      new <- gsub(pat, paste0("\\1", tag, "\\2"), new, perl = TRUE, useBytes = TRUE)
    }
    if (!identical(new, txt)) writeChar(new, f, eos = NULL, useBytes = TRUE)
  }
}

tryCatch({
  qmd <- list.files("analyses", "[.]qmd$", full.names = TRUE)
  dates <- vapply(qmd, page_date, "")
  names(dates) <- sub("[.]qmd$", "", basename(qmd))
  site <- Sys.getenv("QUARTO_PROJECT_OUTPUT_DIR", "_site")
  add_dates(site, dates[!is.na(dates)])
}, error = function(e) warning("Sidebar dates not added: ", conditionMessage(e), call. = FALSE))
