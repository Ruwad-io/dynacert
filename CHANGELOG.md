# Changelog

## 0.1.0 (unreleased)

- flow::polar: order-2 Taylor form (second variational equation, `taylor2`); `count` tries it on a piece order 1 cannot settle, before splitting. flow::section: `section_json` refuses a parameter box outside the problem's box.
- `flow::section`: mean-value form of the displacement (F(m) + J(B)(B − m)); ∂F/∂q from the parameter columns of
  DP; lemma RP-M (displacement monotone in a parameter: a face of the parameter box without zero excludes the whole
  box), `Section::monotone` and `Section::monotone_exclusion`, with a joint bisection of S × Q steered by a probe at
  the centre of Q; `section` command (tasks `count`, `monotone`, `monotone_exclusion`). Fix: `problem_field` reads
  the keys of the `probleme/1` format (`champ`, `parametres`, `pave`) and their English names.
- `flow`: Lohner sets (`Set::Doubleton`, C¹-Lohner with QR) and DΦ from the variational equation, through the
  sparse jet of the extended field (u, V); 100 turns of a rotation keep the enclosure tight. `flow::section`:
  validated first return to a hyperplane (crossing refined in time, crossing over several steps for long sets,
  DP), and a certified count of the zeros of the displacement on a section piece, for a box of parameters (judge:
  `witness::krawczyk_test`; parameter parts in parallel; a degenerate zero is never counted).
- One generic Taylor jet (`flow::taylor_sparse`, `JetNum` for `Iv` and `f64`): sparse fields, each order costs
  O(k) per monomial factor (O(p²) in all, the former dense jet was O(p³)); `Iv` keeps directed rounding.
- `walls`, `orbits` and `tubes` commands (search layer, floating point, never a proof): wall margins of a tube in
  dimension n; Poincaré returns, saddle periodic orbits and homoclinic points; tube construction along an orbit
  piece. Ported from the research code (gtubes, m17) and compared with it on Sprott B and G.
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
- `focal_curve` command: exact focal values (Gaussian rationals, truncated series in ε) along a rational curve of
  parameters, lower Newton polygon and Sturm count of simple positive roots; certified small limit cycles beyond
  the first-order rank bound.
