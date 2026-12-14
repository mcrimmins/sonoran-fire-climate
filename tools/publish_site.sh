#!/usr/bin/env bash
# Render the lab book with the data on this machine and publish it to GitHub Pages
# (gh-pages branch). Run on the project server (nimbus), where the data are:
#   tools/publish_site.sh            # re-run the data catalog pages, then publish
#   tools/publish_site.sh --all      # re-run every page (analyses too), then publish
# See docs/data_catalog.md.
set -euo pipefail
cd "$(dirname "$0")/.."

command -v quarto >/dev/null || { echo "Quarto is not installed (https://quarto.org/docs/download/)"; exit 1; }

# First run only: create an empty gh-pages branch on GitHub if it doesn't exist yet
if ! git ls-remote --exit-code --heads origin gh-pages >/dev/null 2>&1; then
  echo "Creating the gh-pages branch on GitHub"
  empty_tree=$(git hash-object -t tree /dev/null)
  commit=$(git commit-tree "$empty_tree" -m "Initialise gh-pages branch")
  git push origin "$commit:refs/heads/gh-pages"
fi

if [[ "${1:-}" == "--all" ]]; then
  rm -rf _freeze && quarto render           # every page re-runs its code
else
  quarto render catalog/                      # catalog pages always re-run (picks up new data)
  quarto render                               # other pages reuse frozen results unless their code changed
fi
quarto publish gh-pages --no-render --no-prompt --no-browser
echo "Published: https://mcrimmins.github.io/sonoran-fire-climate/"
