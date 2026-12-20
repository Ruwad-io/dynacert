# Contributing

- `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo test --workspace` must pass
  before every commit. CI checks them.
- A new command follows ARCHITECTURE.md §3.
- No research data, no personal paths and no secrets in the repository. Tests on external data go through
  `GNOYAU_PISTES`.
- Comments, documentation and commit messages are written in English. A commit message is one line that states the
  effect, then details if needed.
