# Compute box for Railway: dynacert (release) + Python 3.12 with the same stack as the research Mac.
# The Mac layout (~/recherche/...) is mirrored under /root/recherche, so no research script needs a change.
FROM rust:1-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends m4 cmake clang libclang-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY dynacert/ /src/
RUN cargo build --release -p dynacert --bin dynacert-call --bin dynacert-graph

FROM python:3.12-slim-bookworm
RUN apt-get update && apt-get install -y --no-install-recommends tmux procps rsync \
    && rm -rf /var/lib/apt/lists/* \
    && pip install --no-cache-dir numpy==2.3.5 scipy==1.17.1 gmpy2==2.3.2
ENV HOME=/root PYTHONUNBUFFERED=1 RAYON_NUM_THREADS=8
COPY --from=build /src/target/release/dynacert-call /src/target/release/dynacert-graph \
     /root/recherche/depots-code/dynacert/target/release/
RUN mkdir -p /root/recherche/pistes/bibliotheque-g/target \
    && ln -s /root/recherche/depots-code/dynacert/target/release /root/recherche/pistes/bibliotheque-g/target/release
COPY pistes/ /root/recherche/pistes/
COPY bin/ /usr/local/bin/
COPY VERSION /root/recherche/VERSION
CMD ["/usr/local/bin/start"]
