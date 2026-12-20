# Contribuer

- `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings` et `cargo test --workspace` doivent
  passer avant tout commit. La CI les vérifie.
- Une commande nouvelle suit ARCHITECTURE.md §3.
- Aucune donnée de recherche, aucun chemin personnel, aucun secret dans le dépôt. Les tests sur données externes
  passent par `GNOYAU_PISTES`.
- Messages de commit : en français, une ligne qui dit l'effet, puis le détail si besoin.
