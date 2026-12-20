#!/usr/bin/env bash
# Scan avant envoi : secrets, chemins personnels, adresses, gros fichiers, fichiers de tiers.
# Sortie 0 si rien n'est trouvé ; 1 sinon (chaque ligne trouvée est affichée).
set -u
cd "$(dirname "$0")/.."
fichiers=$(git ls-files 2>/dev/null || find . -type f -not -path './target/*' -not -path './.git/*')
trouve=0
signaler() { echo "[$1] $2"; trouve=1; }
for f in $fichiers; do
  [ -f "$f" ] || continue
  case "$f" in LICENSE|scripts/scanner.sh) continue ;; esac
  grep -nE '(/Users/|/home/[a-z]|C:\\Users)' "$f" | while read -r l; do echo "[chemin personnel] $f:$l"; done
  grep -nE '(gh[pousr]_[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16}|sk-[A-Za-z0-9]{20,}|xox[abp]-[A-Za-z0-9-]{10,}|-----BEGIN [A-Z ]*PRIVATE KEY)' "$f" \
    | while read -r l; do echo "[secret] $f:$l"; done
  grep -noE '[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[a-z]{2,}' "$f" | grep -v 'abonur@ruwad.io' \
    | while read -r l; do echo "[adresse] $f:$l"; done
  taille=$(wc -c < "$f")
  [ "$taille" -gt 1000000 ] && echo "[gros fichier] $f : $taille octets"
done | tee /dev/stderr | grep -q . && trouve=1
exit $trouve
