"""dynacert public API: a thin HTTP front end over the `dynacert-call` binary.

Every call runs in its own process, so a slow or heavy computation can be stopped cleanly:
wall-clock timeout, memory cap, a bounded number of concurrent calls and a per-client rate limit.
"""
import asyncio
import json
import os
import resource
import time
from collections import defaultdict, deque

from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

BIN = os.environ.get("DYNACERT_BIN", "/usr/local/bin/dynacert-call")
TIMEOUT_S = float(os.environ.get("DYNACERT_TIMEOUT_S", "10"))
MAX_BODY = int(os.environ.get("DYNACERT_MAX_BODY", str(1 << 20)))
MAX_MEM = int(os.environ.get("DYNACERT_MAX_MEM", str(2 << 30)))
CONCURRENCY = int(os.environ.get("DYNACERT_CONCURRENCY", "4"))
RATE = int(os.environ.get("DYNACERT_RATE_PER_MIN", "30"))
VERSION = os.environ.get("DYNACERT_VERSION", "0.1.0")
STATIC = os.path.join(os.path.dirname(__file__), "static")

app = FastAPI(title="dynacert", version=VERSION, docs_url="/v1/docs", openapi_url="/v1/openapi.json")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["GET", "POST"], allow_headers=["Content-Type"])

slots = asyncio.Semaphore(CONCURRENCY)
hits: dict[str, deque] = defaultdict(deque)
COMMANDS: list[str] = []


def _limits():
    resource.setrlimit(resource.RLIMIT_AS, (MAX_MEM, MAX_MEM))
    os.setsid()


async def run(command: str, body: bytes) -> tuple[int, bytes, bytes]:
    """Run `dynacert-call <command> -` with the body on stdin. Returns (code, stdout, stderr); code -1 = timeout."""
    proc = await asyncio.create_subprocess_exec(
        BIN, command, "-", stdin=asyncio.subprocess.PIPE, stdout=asyncio.subprocess.PIPE,
        stderr=asyncio.subprocess.PIPE, preexec_fn=_limits,
        env={"RAYON_NUM_THREADS": os.environ.get("RAYON_NUM_THREADS", "2"), "PATH": "/usr/bin:/bin"})
    try:
        out, err = await asyncio.wait_for(proc.communicate(body), TIMEOUT_S)
        return proc.returncode, out, err
    except asyncio.TimeoutError:
        try:
            os.killpg(proc.pid, 9)
        except ProcessLookupError:
            pass
        await proc.wait()
        return -1, b"", b""


def client(request: Request) -> str:
    fwd = request.headers.get("x-forwarded-for", "")
    return fwd.split(",")[0].strip() or (request.client.host if request.client else "?")


def limited(ip: str) -> bool:
    now, q = time.monotonic(), hits[ip]
    while q and now - q[0] > 60:
        q.popleft()
    if len(q) >= RATE:
        return True
    q.append(now)
    return False


def err(status: int, message: str, **extra) -> JSONResponse:
    return JSONResponse({"error": message, **extra}, status_code=status)


@app.on_event("startup")
async def load_commands():
    # the kernel lists its commands in the refusal of an unknown one
    _, _, e = await run("__list__", b"{}")
    text = e.decode(errors="replace")
    if "commands:" in text:
        COMMANDS.extend(c.strip() for c in text.split("commands:", 1)[1].split(","))


@app.get("/v1/health")
async def health():
    return {"status": "ok", "version": VERSION, "commands": len(COMMANDS)}


@app.get("/v1/commands")
async def commands():
    return {"commands": COMMANDS, "count": len(COMMANDS),
            "limits": {"timeout_s": TIMEOUT_S, "max_body_bytes": MAX_BODY, "rate_per_min": RATE}}


@app.post("/v1/call/{command}")
async def call(command: str, request: Request):
    if command not in COMMANDS:
        return err(404, f"unknown command {command!r}", see="/v1/commands")
    if limited(client(request)):
        return err(429, f"rate limit: {RATE} calls per minute")
    body = await request.body()
    if len(body) > MAX_BODY:
        return err(413, f"input larger than {MAX_BODY} bytes")
    try:
        json.loads(body)
    except ValueError as e:
        return err(422, f"INPUT REFUSED: unreadable JSON ({e})")
    if slots.locked():
        return err(503, "all workers busy, retry in a few seconds")
    async with slots:
        t0 = time.perf_counter()
        code, out, e = await run(command, body)
        ms = round((time.perf_counter() - t0) * 1000)
    if code == -1:
        return err(504, f"stopped after {TIMEOUT_S:g} s: run it locally (pip install dynacert) for larger inputs")
    if code != 0:
        return err(422, e.decode(errors="replace").strip()[:4000] or "INPUT REFUSED", elapsed_ms=ms)
    try:
        report = json.loads(out)
    except ValueError:
        return err(500, "the kernel returned unreadable output")
    return JSONResponse({"command": command, "elapsed_ms": ms, "report": report})


@app.get("/")
async def index():
    return FileResponse(os.path.join(STATIC, "index.html"))


app.mount("/static", StaticFiles(directory=STATIC), name="static")
