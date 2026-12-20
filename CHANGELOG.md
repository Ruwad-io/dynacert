# Changelog

## 0.1.0 (unreleased)

- First version extracted from the research repository: arithmetic, Bernstein, verdicts, simplices, single LP
  builder (HiGHS, Clarabel), validated integrator (`flow`), single JSON API, Python bindings.
- Library renamed from its working name to **dynacert** (crate `dynacert`, Python module `dynacert`, binaries
  `dynacert-<command>`, environment variable `DYNACERT_DATA`).
- Everything in English: identifiers, module files, commands, JSON keys, error messages (`INPUT REFUSED`), comments
  and documentation. Old French command names, JSON keys and values are still accepted on input (`legacy` module,
  see GLOSSARY.md); outputs are English only.
- LP builder: default engine `Engine::Auto` = HiGHS, then Clarabel when HiGHS fails (status other than optimal,
  infeasible or unbounded); the report gives `engine` and `fallback`. The JSON door accepts `"engine"`: "auto",
  "highs" or "clarabel". `Engine::Defect` is the old name of `Auto`, kept for callers. Case: division V6 of H(3).
- `focal_rank` command (`focal` module): exact rank mod p of the linear parts of the focal values of a planar
  polynomial field (general equilibrium or affine complex family); lower bounds on small limit cycles.
