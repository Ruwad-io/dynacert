# gnoyau architecture

## 1. Layers

```
 front ends    g* binaries (10-line wrappers)             Python gnoyau_py (appeler, commandes)
                         \                                 /
 interface                 api::appeler(name, JSON) -> JSON     entree (shared JSON parsing)
                                       |
 certificates  tranche  tranche_u  graphe  plage  dulac  degenere  nonexistence  regimes  analyse
               persistance  cones_*  fourier  mh_flot  seuils_edp  echelle  recollement  temoin  lean_emul
                                       |
 search        lp (HiGHS by default, Clarabel)          flot (validated Taylor integrator)
 (proves nothing)                      |
 judges        bernstein   verdict (three outcomes)   simplexe
                                       |
 foundation    arith (Iv: f64 with directed rounding; Q: GMP rationals)   poly   algebre
```

A layer only calls the layers below it. Search modules propose; judges prove. A "proved" result always goes
through an exact or directed-rounding judge.

## 2. Rules

1. **One place per function.** One arithmetic, one sign judge, one LP builder, one integrator. No copies.
2. **Zero settings.** An internal parameter (depth, margin, radius, degree) follows a fixed rule (`Regles::defaut()`
   in each module) and the report returns the value used. It is never read from user input without a written
   default.
3. **Existing solvers only.** HiGHS and Clarabel are called, never rewritten. Slowness is fixed with a better
   solver, a warm start or a smaller problem.
4. **Well-known libraries first**: rug (GMP, MPFR), rayon, serde_json, HiGHS, Clarabel; nalgebra or faer for dense
   linear algebra.
5. **Three outcomes.** A judge returns "proved", "not concluded" or "false" (with an exact witness). An unreadable
   input is refused (`Err`, `ValueError`), never accepted by default.
6. **Replace only after comparison.** A module replaces an older one only if the outputs are identical on real
   inputs; the comparison test stays in `tests/`.
7. **English** for comments, documentation and commit messages. Code identifiers are still mostly French; see the
   changelog for the renaming plan.

## 3. Adding a command

1. Write the module in `crates/gnoyau/src/<name>.rs`, with `Regles::defaut()` and a function
   `appeler_json(&Value) -> Result<Value, String>`.
2. Add a line to `api::COMMANDES` and a branch to `api::appeler`.
3. Add `crates/gnoyau/tests/<name>.rs`: at least one proved case, one refused case and one non-regression case.
4. If a binary is useful, write it as a wrapper around `api::appeler` (see `src/bin/gplage.rs`).

The Python front end needs no change: `gnoyau_py.appeler("<name>", json)` works as soon as step 2 is done.

## 4. Tests

- `crates/gnoyau/tests/*.rs`: integration tests per module; data in `tests/donnees/` (small, publishable).
- Tests on external data read the folder given by `GNOYAU_PISTES` and are skipped when it is unset. When it is
  set, a missing file is a failure, never a silent pass.
- `crates/gnoyau_py/tests/`: Python tests of the front end (pytest).
- `crates/gnoyau/benches/`: median timings, no external dependency.

## 5. Stable strings

Error messages are part of the interface: external scripts parse the prefix `ENTREE REFUSEE`. Do not translate or
reword it without updating those scripts in the same change.
