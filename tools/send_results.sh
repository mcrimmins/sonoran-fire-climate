#!/usr/bin/env bash
# Send results made on this machine (the ThinkStation) to the ThinkCentre, which publishes the site:
#   tools/send_results.sh <dataset key> [<dataset key> ...]
# A dataset key is a name under datasets: in config.yml with "in: processed". Only results in this machine's own
# processed/ folder are sent. Nothing is deleted on the ThinkCentre, and a file that is newer there is kept.
# Goes to "nimbus", a name set in ~/.ssh/config (docs/workflow.md). SONORAN_RESULTS_DEST=host:folder overrides it.
set -euo pipefail
cd "$(dirname "$0")/.."
dest="${SONORAN_RESULTS_DEST:-nimbus:sonoran-fire-climate}"
[[ $# -ge 1 ]] || { sed -n '2,7p' "$0"; exit 1; }

for key in "$@"; do
  # Path inside processed/, or empty when the dataset isn't a result made here
  dir=$(Rscript --no-echo -e 'suppressMessages(source("R/setup.R")); cfg <- load_config(); k <- commandArgs(TRUE)[1]
    if (is.null(cfg$datasets[[k]])) stop("no dataset called ", k, " in config.yml", call. = FALSE)
    p <- data_path(k, cfg = cfg); root <- paste0(cfg$processed_dir, "/"); if (startsWith(p, root)) cat(substring(p, nchar(root) + 1))' "$key")
  [[ -n "$dir" ]] || { echo "$key is not in this machine's processed/ folder (it is input data), so it was not sent"; exit 1; }
  [[ -d "processed/$dir" ]] || { echo "$key has no results yet: processed/$dir is missing"; exit 1; }
  echo "Sending $key ($(du -sh "processed/$dir" | cut -f1))"
  rsync -a --update --info=progress2,stats1 "processed/$dir/" "$dest/processed/$dir/"
done
echo "Sent. Next, on the ThinkCentre: git pull && tools/publish_site.sh"
