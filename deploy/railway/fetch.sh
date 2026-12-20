#!/bin/sh
# Brings a job back from the Railway box: log + produced files, put back at their path under ~/recherche.
# Usage: RAILWAY_PROJECT=<id> ./fetch.sh NAME [--log-only]
# The log goes to ./jobs/NAME.log; outputs overwrite the local files with the same path.
set -e
: "${RAILWAY_PROJECT:?set RAILWAY_PROJECT to the project id}"; S=${RAILWAY_SERVICE:-boite}; E=${RAILWAY_ENV:-production}
HERE=$(cd "$(dirname "$0")" && pwd); mkdir -p "$HERE/jobs"
r() { railway ssh -p "$RAILWAY_PROJECT" -s "$S" -e "$E" -- "$@"; }
r cat /data/jobs/$1/journal.log > "$HERE/jobs/$1.log"
echo "log: $HERE/jobs/$1.log ($(wc -l < "$HERE/jobs/$1.log") lines)"
[ "$2" = "--log-only" ] && exit 0
r sh -c "test -e /data/jobs/$1/fini && cat /data/jobs/$1/fini" || { echo "job $1 not finished"; exit 1; }
r sh -c "cd /data/jobs/$1/sorties && tar czf - . | base64" | base64 -d | tar xzvf - -C ~/recherche
