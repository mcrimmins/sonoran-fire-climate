#!/usr/bin/env bash
# Make the small data files that the walkthroughs of the data sources read, and upload them to GitHub, where the
# walkthroughs download them from. Run on the ThinkCentre:
#   tools/share_walkthrough_data.sh                  # all of them
#   tools/share_walkthrough_data.sh fire_records     # only these
# The files become PUBLIC, as part of the release "walkthrough-data". Uploading again replaces them.
set -euo pipefail
cd "$(dirname "$0")/.."
tag=walkthrough-data
command -v gh >/dev/null || { echo "The GitHub command line tool (gh) is missing: https://cli.github.com"; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "Sign in to GitHub first: gh auth login"; exit 1; }

Rscript R/build_walkthrough_data.R "$@"
dir=$(Rscript --no-echo -e 'suppressMessages(source("R/setup.R")); cat(data_path("walkthroughs"))')
files=()
if [[ $# -gt 0 ]]; then for n in "$@"; do files+=("$dir/$n.rds"); done; else files=("$dir"/*.rds); fi

if ! gh release view "$tag" >/dev/null 2>&1; then
  gh release create "$tag" --latest=false --title "Data for the walkthroughs" \
    --notes "Small slices of public datasets, read by the scripts in walkthroughs/. Sources and terms: docs/data_manifest.csv."
fi
gh release upload "$tag" "${files[@]}" --clobber
echo "Uploaded. The walkthroughs can now be run on any computer."
