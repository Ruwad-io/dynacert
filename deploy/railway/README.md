# Compute box on Railway

A Railway service that runs heavy dynacert jobs instead of the research Mac. It computes nothing by
itself: it waits for jobs started over `railway ssh`. Outputs stay on a volume at `/data`.

```
Mac                          Railway service
prepare.sh ──> context ──>   railway up ──> image (dynacert release + Python 3.12)
railway ssh -- job NAME ...  ──> /data/jobs/NAME/journal.log, sorties/
fetch.sh NAME  <───────────────  log + produced files, put back at their path
```

- The image builds `dynacert-call` and `dynacert-graph` at a fixed commit (`git archive`, so
  uncommitted work is ignored) and puts them at the paths the research scripts expect.
- Python 3.12 with numpy 2.3.5, scipy 1.17.1, gmpy2 2.3.2: pickles written on the box load on the Mac.
- The `~/recherche/...` layout is mirrored under `/root/recherche`: no script needs a change.
- `RAYON_NUM_THREADS=8` by default. On a 24 vCPU service, two jobs at 8 threads fit, three at most.

## First setup (once)

```
railway init --name recherche-calcul --workspace "<workspace>"
railway add -s boite
railway volume add -m /data
```

## Deploy or update the code

```
./prepare.sh /tmp/ctx [SHA] [folders...]
cd /tmp/ctx && railway up -d -p $RAILWAY_PROJECT -s boite -e production
```
A redeploy restarts the box: running jobs die, `/data` stays. Wait for jobs to finish first.

## Run, watch, fetch

```
railway ssh -p $RAILWAY_PROJECT -s boite -- job NAME DIR COMMAND...
railway ssh -p $RAILWAY_PROJECT -s boite -- status
RAILWAY_PROJECT=... ./fetch.sh NAME [--log-only]
```
`DIR` is relative to `~/recherche`. Example:
`job m17_O pistes/catalogue-cibles/m17 python3 -u m17auto.py O --nproc 8`.

Always pass `-p` and `-s`: a folder may be linked to another Railway project by default.
