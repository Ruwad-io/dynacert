# Changelog

## 0.1.0 (unreleased)

- First version extracted from the research repository: arithmetic, Bernstein, verdicts, simplices, single LP
  builder (HiGHS, Clarabel), validated integrator (`flow`), single JSON API, Python bindings.
- Library renamed from its working name to **dynacert** (crate `dynacert`, Python module `dynacert`, binaries
  `dynacert-<command>`, environment variable `DYNACERT_DATA`).
- Everything in English: identifiers, module files, commands, JSON keys, error messages (`INPUT REFUSED`), comments
  and documentation. Old French command names, JSON keys and values are still accepted on input (`legacy` module,
  see GLOSSARY.md); outputs are English only.
