# dynacert.ruwad.io: public API and site

A FastAPI front end over `dynacert-call`. Each call runs in its own process with a 10 s wall-clock
limit, a 2 GB memory cap, 4 concurrent calls at most and 30 calls per minute per client.
`/` serves the site (`static/index.html`), `/v1/docs` the interactive API reference.

| Route | Role |
|---|---|
| `GET /v1/health` | status, version, number of commands |
| `GET /v1/commands` | command names and limits |
| `POST /v1/call/{command}` | JSON in, `{command, elapsed_ms, report}` out; 422 refused, 429 rate, 504 timeout |

Settings (environment): `DYNACERT_TIMEOUT_S`, `DYNACERT_MAX_BODY`, `DYNACERT_MAX_MEM`,
`DYNACERT_CONCURRENCY`, `DYNACERT_RATE_PER_MIN`, `RAYON_NUM_THREADS` (default 2).

## Deploy on Railway

From the repository root (the Dockerfile builds `dynacert-call` from the workspace):

```
railway init --name dynacert            # once
railway add -s web                      # once
railway variables -s web --set RAILWAY_DOCKERFILE_PATH=deploy/web/Dockerfile
railway up -d -s web
railway domain dynacert.ruwad.io -s web # prints the CNAME target for the DNS
```

DNS (OVH, zone ruwad.io): `dynacert CNAME <target given by Railway>.`
