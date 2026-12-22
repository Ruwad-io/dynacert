# Selecting a reusable library with certified cost

Each bit of `target` is an obligation. A one in mask `library[j]` says that
entry j discharges that obligation. Masks have the same positive length.
For a periodic interpretation, bits stand for residues of a common period.
For a finite set of tasks they are simply task indices. All indices start at
zero. A selected entry can be used repeatedly. Its acquisition cost is paid
once. The optional list `costs` contains nonnegative integers, defaulting to
one per entry. Use zero for a lemma already available.

```python
import dynacert

data = dict(target="111111", library=["111000", "100110", "010101", "001011"])
proposal = dynacert.call("lemma_cover", dict(data, task="plan"))
evidence = proposal["certificate"]
report = dynacert.call("lemma_cover", dict(data, task="check", certificate=evidence))
assert report["verdict"] == "optimal"
assert report["price"] == {"lower": 3, "upper": 3}
assert report["packing_lower"] == 2
assert report["count"]["words"] == "0"
```

The example requires covering the six edges of a tetrahedron by their
endpoints. Every pair misses an edge and every triple works. The integer
count closes the gap left by the fractional bound. The same JSON can be
sent to `dynacert::api::call("lemma_cover", &request)` or to
`dynacert-call lemma_cover request.json`. The shared fixture is in
[`tests/common/lemma_cover.json`](tests/common/lemma_cover.json).

## Meaning of the answers

* `plan` returns an untrusted proposal with verdict `planned`. HiGHS
  proposes a cover and prices for the linear relaxation. If proposal fails,
  the full library and elementary weights provide a fallback.
* `check` replays a certificate using integer operations only. The default
  `solve` performs both steps. Invalid data or evidence return an error.
* `uncovered` exhibits a required position absent from the entire library.
* `bounded` encloses the best acquisition cost between two proved integers.
  `optimal` means these coincide. Only the price is optimized. The
  `entries` interval bounds the minimum cardinality, which may be achieved
  by another selection.
* The input masks are assumptions. This operation alone does not establish
  that an entry is a valid mathematical lemma, or that its mask is accurate.
  Its lower bound concerns the supplied catalogue and the specified way of
  combining entries.

## Evidence accepted by the checker

A gap witness is `{"missing":i}`. Otherwise `selected` is a list of distinct
entry indices covering all required positions. Its price is an upper bound.

Each group in `packing` gives a positive `unit` and a list `weights` of
pairs [position, weight]. Positive weights are placed only on required
positions, at most once in the entire packing. The charge to an entry is
the sum over groups of its covered weight divided by the group's unit and
rounded up **within that group**. The checker requires this charge to fit
the entry's cost. Any cover therefore costs at least the sum of the
rounded-up group totals. An empty packing is valid.

An optional `count` consists of required `positions`, a positive `unit` u
and a normalized `budget` b. Each entry is charged floor(cost/u).
Zero-charge entries must miss the tested positions. For each subset S of
those positions the checker counts ordered words of exact charge b whose
letters miss S. Only positive-charge entries and one idle letter of charge
one are used. Dynamic programming on the last letter and inclusion-exclusion
over S count exactly the words covering every tested position. A cover
of cost less than u(b+1) could be converted to such a word by dropping
zero-charge entries and padding with idle letters. A zero count proves the
lower bound u(b+1). A positive count alone can be inconclusive. The count
uses GMP integers and is reported as a decimal string.

## Additional interpretation for periodic Ramsey laws

The `height` and `term_depth` fields refer only to the interpreted
bounded-rank sequent calculus Z for periodic Paris–Harrington gates of
rank at least eight. In this interpretation a proof of height h depends
on strictly fewer than 2^h useful imports. At most k selected laws allow
binary dispatch of height at most ceil(log2(max(1,k))) + 4 with term
depth zero. These fields provide no proof length or runtime guarantee for
arbitrary masks, Lean proofs or safety problems. The command checks
integer evidence. It does not invoke a proof assistant.

## Limits

The report includes the complete policy in `rules`. Periods up to 4096,
up to 2048 entries and at most 2^20 mask cells are allowed. The maximum
entry price is 10^6 and individual weights are at most 2^48. The optional
count is limited to 16 positions, normalized budget 64 and
2^n(n+b+1)(b+1) at most 2^23. The two solver runs have separate proposal
limits. Replaying a certificate never calls the solver.
