# dynacert: command-line tools and Python module in one image.
#
#   docker run --rm -v "$PWD:/work" ghcr.io/ruwad-io/dynacert dynacert-call min input.json
#   docker run --rm -it ghcr.io/ruwad-io/dynacert python      # then: import dynacert
#
# Build context: the root of this repository.
FROM rust:1-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends m4 cmake clang libclang-dev python3-pip python3-venv \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . /src/
RUN cargo build --release --locked -p dynacert --bins \
    && mkdir /out \
    && find target/release -maxdepth 1 -type f -name 'dynacert-*' -perm -u+x -exec cp {} /out/ \;
RUN python3 -m venv /venv && /venv/bin/pip install --no-cache-dir "maturin>=1.5,<2" \
    && /venv/bin/maturin build --release --locked --out /wheels -m crates/dynacert_py/Cargo.toml

FROM python:3.12-slim-bookworm
LABEL org.opencontainers.image.source="https://github.com/Ruwad-io/dynacert" \
      org.opencontainers.image.description="Certified dynamics kernel: dynacert-* tools and the dynacert Python module" \
      org.opencontainers.image.licenses="Apache-2.0"
COPY --from=build /out/ /usr/local/bin/
COPY --from=build /wheels /tmp/wheels
RUN pip install --no-cache-dir /tmp/wheels/*.whl && rm -rf /tmp/wheels
COPY examples /opt/dynacert/examples
COPY LICENSE NOTICE /opt/dynacert/
RUN useradd --create-home dynacert
USER dynacert
WORKDIR /work
CMD ["python", "/opt/dynacert/examples/quickstart.py"]
