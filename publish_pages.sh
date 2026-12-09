#!/bin/bash
# Publish the built viewer (index.html + tile pyramids) to the gh-pages branch as ONE fresh commit,
# force-pushed, so rebuilds never pile up ~400 MB of old tiles in the history.
# Usage: ./publish_pages.sh [viewer_dir] [remote_url]
set -euo pipefail
VIEWER=${1:-/net/texel/data/users/rinaldi/roman_test/viewer}
REMOTE=${2:-$(git -C "$(dirname "$0")" remote get-url origin)}
TMP=/net/texel/data/users/rinaldi/tmp/gh_pages_build
rm -rf "$TMP"; mkdir -p "$TMP"
cp "$VIEWER/index.html" "$TMP/"
# only the tile pyramids that index.html references ("Url": "<name>_files/"); .dzi/.log not needed
for n in $(grep -o "\"Url\": \"[A-Za-z0-9_-]*_files/\"" "$VIEWER/index.html" | sed "s/.*\"\\([A-Za-z0-9_-]*_files\\)\/\"/\\1/" | sort -u); do cp -r "$VIEWER/$n" "$TMP/"; done
# candidate inspection pages (products.html + pages/), always included when built, so any publish keeps them
PRODUCTS=${PRODUCTS:-/net/texel/data/users/rinaldi/roman_test/products_v3}   # v3 since Dec 9 (cat, tmpl, stamps; no PNG pages)
if [ -f "$PRODUCTS/products.html" ]; then cp "$PRODUCTS/products.html" "$TMP/"; cp -r "$PRODUCTS/pages" "$TMP/"; fi
if [ -f "$PRODUCTS/cat/meta.json" ]; then cp -r "$PRODUCTS/cat" "$TMP/"; rm -f "$TMP/cat/"*.log; fi
if [ -f "$PRODUCTS/tmpl/meta.json" ]; then cp -r "$PRODUCTS/tmpl" "$TMP/"; fi
# stamp tiles: own setting, so a rebuild never silently falls back to an older set (Dec 9: products_v3/stamps, aligned, with BLUE)
STAMPS=${PRODUCTS_STAMPS:-/net/texel/data/users/rinaldi/roman_test/products_v3/stamps}
if [ -f "$STAMPS/index.json" ]; then mkdir -p "$TMP/stamps"; cp "$STAMPS/index.json" "$TMP/stamps/"; for d in "$STAMPS"/*/; do cp -r "$d" "$TMP/stamps/"; done; echo "stamps from $STAMPS"; else echo "WARNING: no stamps at $STAMPS"; fi
touch "$TMP/.nojekyll"                                      # serve as-is, skip the Jekyll build
cd "$TMP"
git init -q; git config gc.auto 0                 # no background auto-gc: it raced the rm -rf of the next build (Dec 9)
git checkout -q --orphan gh-pages
git add -A
git -c user.name="Pierluigi Rinaldi" commit -q -m "Viewer build $(date +%Y-%m-%d)"
echo "files: $(git ls-files | wc -l)   size: $(du -sh --exclude=.git . | cut -f1)"
[ "${DRYRUN:-0}" = 1 ] && { echo "DRYRUN: not pushing"; exit 0; }
git push -f "$REMOTE" gh-pages
echo "pushed to $REMOTE (gh-pages)"
