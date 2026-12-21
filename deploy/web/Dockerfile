# dynacert public API and site. Build context: the root of the dynacert repository.
FROM rust:1-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends m4 cmake clang libclang-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . /src/
RUN cargo build --release -p dynacert --bin dynacert-call

FROM python:3.12-slim-bookworm
RUN pip install --no-cache-dir fastapi==0.115.6 "uvicorn[standard]==0.34.0"
COPY --from=build /src/target/release/dynacert-call /usr/local/bin/dynacert-call
COPY deploy/web/app.py /app/app.py
COPY deploy/web/static /app/static
WORKDIR /app
ENV PYTHONUNBUFFERED=1
CMD ["sh", "-c", "uvicorn app:app --host 0.0.0.0 --port ${PORT:-8080} --proxy-headers --forwarded-allow-ips='*'"]
