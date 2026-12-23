#!/bin/sh
# Public competition logs, about 470 MB. Usage: IGC_DIR=/some/dir ./fetch.sh   (needs the gh command)
# These are real people's flights. Use them in aggregate.
set -e
D=${IGC_DIR:?set IGC_DIR}
get() { # repo, path pattern, output folder
  mkdir -p "$D/$3"
  gh api "repos/$1/git/trees/HEAD?recursive=1" --jq '.tree[].path' | grep -E "$2" |
  while read -r p; do
    n=$(printf %s "$p" | cksum | cut -d' ' -f1)
    gh api -H 'Accept: application/vnd.github.raw' "repos/$1/contents/$(printf %s "$p" | sed 's/ /%20/g')" > "$D/$3/$n.igc"
  done
}
get igclib/igclib '^tests/data/race/1_all/.*\.igc$' brazil2019
for y in 2024 2025 2026; do for d in 1 2; do
  get BarlowR/igc-comp-analysis-web "^public/archive/chelan$y/day$d/.*\.igc$" "chelan${y}_day$d"
done; done
