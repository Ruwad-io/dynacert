# dynacert architecture

## 1. Layers

```
 front ends    dynacert-* binaries (10-line wrappers)      Python dynacert (call, commands)
                         \                                 /
 interface        api::call(name, JSON) -> JSON    input (shared JSON parsing)   legacy (old names)
                                       |
 certificates  slice  slice_u  graph  param_range  dulac  degenerate  nonexistence  regimes  analysis
               persistence  *_cones  fourier  mh_flow  pde_thresholds  scale  gluing  witness  lean_emul
               exclusion  separatrix  toric_dulac  cad2  lienard  shooting
                                       |
 search        lp (HiGHS by default, Clarabel; lp::conic: exp cones)    flow (validated Taylor integrator)
               walls  orbits  tubes (floating-point orbit and tube search on the f64 jets of flow)
 (proves nothing)                      |
 judges        bernstein   verdict (three outcomes)   simplex
                                       |
 foundation    arith (Iv: f64 with directed rounding; Q: GMP rationals)   poly   algebra
```

A layer only calls the layers below it. Search modules propose; judges prove. A "proved" result always goes
through an exact or directed-rounding judge.

## 2. Rules

1. **One place per function.** One arithmetic, one sign judge, one LP builder, one integrator. No copies.
2. **Zero settings.** An internal parameter (depth, margin, radius, degree) follows a fixed rule (`Rules::standard()`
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
7. **English** everywhere: identifiers, commands, JSON keys, messages, comments, documentation and commits.
   Old French input names are accepted only through the `legacy` module (see GLOSSARY.md).

## 3. Adding a command

1. Write the module in `crates/dynacert/src/<name>.rs`, with `Rules::standard()` and a function
   `call_json(&Value) -> Result<Value, String>`.
2. Add a line to `api::COMMANDS` and a branch to `api::call`.
3. Add `crates/dynacert/tests/<name>.rs`: at least one proved case, one refused case and one non-regression case.
4. If a binary is useful, write it as a wrapper around `api::call` (see `src/bin/dynacert-param-range.rs`).

The same registry serves Rust, the CLI and PyO3. Python's `dynacert.call(name, input)` accepts
a dictionary and returns Python data, or accepts and returns JSON text. Both modes call the same Rust
function. Keep the existing JSON interface stable and exercise both paths with the same witness.
Keep search, certificate checking and mathematical verdicts in Rust. Record their costs separately.

## 4. Tests

- `crates/dynacert/tests/*.rs`: integration tests per module; data in `tests/data/` (small, publishable).
- Tests on external data read the folder given by `DYNACERT_DATA` and are skipped when it is unset. When it is
  set, a missing file is a failure, never a silent pass.
- `crates/dynacert_py/tests/`: Python tests of the front end (pytest).
- `crates/dynacert/benches/`: median timings, no external dependency.

## 5. Stable strings

Error messages are part of the interface: external scripts parse the prefix `INPUT REFUSED` (it was
`ENTREE REFUSEE` before 0.1.0). Do not reword it without updating those scripts in the same change.

## 6. Parametric planar systems

[The Liénard command](LIENARD.md) checks polynomial families affine in the second coordinate.
It reuses the tensor algebra, partial Bernstein basis conversion, and exact order and deflation in `scale`.

[Scalar shooting](SHOOTING.md) combines rational root comparisons, exact polynomial residuals and the shared LP for barrier discovery.
