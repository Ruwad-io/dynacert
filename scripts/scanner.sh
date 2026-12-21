#!/usr/bin/env bash
# Pre-push scan: secrets, personal paths, e-mail addresses, large files.
# Usage: scripts/scanner.sh [--history]
#   --history also scans every added line of every commit.
# Exit 0 if nothing is found; 1 otherwise (each match is printed).
set -u
cd "$(dirname "$0")/.."
paths='(/Users/|/home/[a-z]|C:\\Users)'
secrets='(gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|AKIA[0-9A-Z]{16}|sk-[A-Za-z0-9_-]{20,}|xox[abp]-[A-Za-z0-9-]{10,}|-----BEGIN [A-Z ]*PRIVATE KEY)'
emails='[A-Za-z0-9][A-Za-z0-9._%+-]*@[A-Za-z0-9.-]+\.[a-z]{2,}'
allowed='abonur@ruwad.io|noreply@anthropic.com|noreply@github.com|[0-9]+\+abonur@users.noreply.github.com'
found=0
report() {
  local text; text=$(cat)
  printf '%s\n' "$text" | grep -nE "$paths" | sed "s|^|[personal path] $1:|"
  printf '%s\n' "$text" | grep -nE "$secrets" | sed "s|^|[secret] $1:|"
}
{
  git ls-files -z | while IFS= read -r -d '' f; do
    [ -f "$f" ] || continue
    case "$f" in LICENSE|scripts/scanner.sh) continue ;; esac
    report "$f" < "$f"
    grep -noE "$emails" "$f" | grep -vE "$allowed" | sed "s|^|[address] $f:|"
    size=$(wc -c < "$f")
    [ "$size" -gt 1000000 ] && echo "[large file] $f: $size bytes"
  done
  if [ "${1:-}" = "--history" ]; then
    git log --all -p --format='commit %h' -- . ':!scripts/scanner.sh' | grep -E '^\+[^+]' | report history
    git log --all --format='%ae%n%ce' | sort -u | grep -vE "^($allowed)\$" | sed 's|^|[author address] history: |'
    git log --all -p --format='' -- . ':!scripts/scanner.sh' | grep -E '^\+[^+]' | grep -oE "$emails" \
      | grep -vE "$allowed" | sort -u | sed 's|^|[address] history: |'
  fi
} | tee /dev/stderr | grep -q . && found=1
exit $found
