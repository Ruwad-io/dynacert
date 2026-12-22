# Majority closure on a finite Boolean relation

The `majority_trace` command checks whether a given target belongs to the closure of a nonempty explicit relation under coordinatewise majority of three words. The closure allows the operation to be applied repeatedly. It also reports the minimum Hamming distance to an **original** row.

## Input and output

Supply `rows` as a nonempty list of nonempty equal-length sign strings, and `target` as a string of the same length. Each character must be `+` or `-`. Duplicate rows are allowed. Indices start at zero. In Rust, the CLI and Python use `dynacert::api::call("majority_trace", &value)`, `dynacert-call majority_trace -` and `dynacert.call("majority_trace", value)` respectively.

Every certificate identifies a `nearest` row. Replay checks that no original row has smaller distance. Ties are allowed.

| Result | Certificate in addition to `nearest` | Meaning |
|---|---|---|
| `proved` and `distance` zero | none | The target occurs in the input. |
| `false` | `missing_pair`, two nondecreasing position indices | No row agrees on both positions. They can coincide. |
| `proved` and `distance` positive | `cover`, a strictly increasing list of row indices, and `triple`, three row indices | The cover agrees with the target on every pair. The majority of the triple is absent from the input. |

In the last case, `absent_majority` gives the actual missing majority and `robust_through` equals `distance - 1`. Deleting any number of coordinates up to that bound leaves a relation that fails closure under majority. The witnessing triple may depend on the deletion. At `distance` deletions the projected target can first coincide with an original row. Other failures of closure may persist. In both other cases these fields are null. No verdict about closure of the entire family follows from rejecting a single target.

Add the returned `certificate` to the original input to replay. Replay checks the indicated evidence, including absence of the claimed triple's majority. A valid cover or triple need not be the one selected by search. Malformed input, invalid indices, unexpected fields and incorrect witnesses produce an error.

## Why this works

A pattern missing on some pair stays missing under majority because any two majorities among three rows share an index. Conversely, suppose every pair can be matched, including repeated positions. For a requested set of at least three coordinates, choose three of them. Recursively match the set with one of those positions omitted in turn. The majority of the three results matches every requested position. This is the Boolean two-projection property, see [Mary and Strozecki, Lemma 21](https://dmtcs.episciences.org/5549/pdf#page=14). Projection preserves the pair witnesses. Fewer than the minimum distance many deletions cannot put the target in the projected relation.

To find an actual triple, let `x` be a closest row, `S` the coordinates it matches and `i` a coordinate it misses. Among rows matching `i`, choose `z` with the fewest disagreements on `S`. It has at least one such disagreement `j`, since otherwise it is closer than `x`. Take a row `a` matching `i,j`. The majority of `x,z,a` matches `i`, keeps all the agreements of `z` on `S` and also matches `j`. Its presence would contradict the choice of `z`. The missing majority can differ from the target.

The pair test packs the indices of agreeing rows at each coordinate into a bit mask. Equal masks have the same pair witnesses and can share one representative. Two masks must intersect. With `n` coordinates, `m` rows, `b = ceil(m/64)` and `d` distinct masks, search uses $O(nm+nb\log(d+1)+d^2 b)$ time and $O(db+m)$ extra space beyond the original relation and target. The pair test in replay only needs the rows of the supplied cover. Distance and absence are always checked on the full relation. The command does not enumerate the closure or try all triples.

## Examples

§§§python
import dynacert

p = {"rows": ["+--", "-+-", "--+"], "target": "---"}
r = dynacert.call("majority_trace", p)
assert r["verdict"] == "proved" and r["distance"] == 1
assert r["absent_majority"] == "---"
assert dynacert.call("majority_trace", dict(p, certificate=r["certificate"])) == r
bad = dynacert.call("majority_trace", {"rows": ["--", "++"], "target": "+-"})
assert bad["verdict"] == "false" and bad["certificate"]["missing_pair"] == [0, 1]
§§§

For a target needing more than one majority level, take length five, the all-minus target, and all ten words having exactly two minus signs. Every pair can be matched. Three input words have only six minus signs in total, so their majority has at most three. The reported distance is three, and every projection erasing at most two sites still fails majority closure.
