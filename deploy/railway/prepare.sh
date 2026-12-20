#!/bin/sh
# Builds the context sent to Railway: dynacert at a fixed commit + the .py/.sh/.md of the research folders.
# Usage: ./prepare.sh OUT [SHA] [FOLDER...]
#   SHA: dynacert commit (default HEAD); uncommitted changes are ignored.
#   FOLDER: folders under ~/recherche/pistes to ship (default: those of the M17 catalogue pass).
# .pkl caches and files over 2 MB are left out; copy them into OUT by hand when a job needs them.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(git -C "$HERE" rev-parse --show-toplevel)
out=$1; sha=${2:-HEAD}; shift 2 2>/dev/null || shift $#
folders=${*:-"bibliotheque-g/outils catalogue-cibles/m17 catalogue-cibles/rossler-g catalogue-cibles/sprott catalogue-cibles/chen-g"}
P=${PISTES:-~/recherche/pistes}
rm -rf "$out"; mkdir -p "$out/dynacert" "$out/pistes"
git -C "$REPO" archive "$sha" | tar -x -C "$out/dynacert"
full=$(git -C "$REPO" rev-parse "$sha")
for f in $folders; do
  (cd "$P" && find "$f" -type f \( -name '*.py' -o -name '*.sh' -o -name '*.md' \) -size -2M \
     -not -path '*/__pycache__/*' -not -path '*/.venv/*' -print0 | rsync -a --from0 --files-from=- . "$out/pistes/")
done
cp -R "$HERE/Dockerfile" "$HERE/bin" "$out/"
echo "dynacert $full; folders: $folders; $(date -u +%FT%TZ)" > "$out/VERSION"
cat "$out/VERSION"; du -sh "$out"
