# Shattered columns of an explicit sign table

The command `shattered_columns` asks whether some set of at least
`min_columns` columns realizes every binary pattern among the supplied rows.
It accepts a nonempty rectangular list `patterns` of nonempty strings over
`-` and `+` and a nonnegative integer goal. Repeated rows are allowed.

```python
import dynacert

table = dict(patterns=["---", "+--", "-+-", "++-", "--+"], min_columns=2)
r = dynacert.call("shattered_columns", table)
assert r["verdict"] == "proved"
assert r["certificate"] == {"columns": [0, 1], "extensions": [0, 1, 2, 3]}
assert dynacert.call("shattered_columns", dict(table, certificate=r["certificate"])) == r
```

Rust uses `dynacert::api::call("shattered_columns", &data)`. CLI and PyO3
use the same registry. Indices start at zero. The certificate gives
strictly increasing columns and an original row index for each word.
Bit `j` of the word index specifies column `columns[j]`, with `+` for one.
The empty projection has one extension. Replay checks every indicated
entry of the original table. It accepts any valid projection between the
two counting bounds. Invalid claims or malformed inputs are refused.

## Bounds and verdicts

Let H be `distinct_patterns`, the number of different rows. Drop constant
columns and keep one column from each class of identical or mutually
complementary columns. The remaining width s is `distinct_splits`.
This preserves both H and the maximum projection size, since a shattered
set cannot contain a constant or two columns of the same class.

* `count_upper` is the smaller of s and floor(log2 H). Each pattern needs
  its own row.
* `count_lower` is the smallest d such that the sum of the binomial
  coefficients C(s,i) over 0 ≤ i ≤ d reaches H. The shift proof below
  produces a projection of at least that size. The recurrence stops
  as soon as the sum reaches H, using exact u128 products.
* `proved` gives a checked projection meeting the goal.
* `false` means that the goal exceeds `count_upper`, recomputed on replay.
* `not concluded` means that the checked projection misses the goal and
  the counting upper bound still allows it.

For example, the rows `["+-----", "-+--+-", "--+--+", "---+++"]`
produce just one column under the fixed sweep. Replaying
`{"columns":[4,5],"extensions":[0,1,2,3]}` proves a goal of two.
The sweep does not find the maximum in general.

## Why one sweep works

Use each distinct row once. Process columns in reverse order. Change a
plus to a minus precisely when the row with that one change is absent.
A shift preserves cardinality. A family closed downwards in an earlier
coordinate stays so, because the two new sections are the union and
intersection of the two previous sections. The final family is closed
downwards in all coordinates. A constant column ends up negative.
For two columns in one split class, the one processed first loses all
pluses since its unprocessed mate forbids any matching row. At most s
columns can carry a plus at the end. Thus some final row has at least
`count_lower` pluses. Its positive support is shattered in that final
family. A shift cannot create a new shattered set. Off the shifted column
projections are unchanged. On that column a surviving plus needs both
original extensions.

After sorting the original rows, the implementation tracks equal
unprocessed prefixes by adjacent common prefix lengths and gives equal
processed suffixes a common integer rank. Within a prefix, minus entries
precede plus entries. A recorded suffix rank therefore tests for the
matching minus in constant time. Each pass is linear in the row count.
Original rows are scanned again for extensions. Checking an already parsed
witness takes O(d 2^d) entry comparisons at positive dimension d, after
the counting bounds have been recomputed from the input. All choices of
order are fixed. There are no search settings or numerical tolerances.

The certificate only concerns the supplied table. Its origin or the
completeness of an external list of permitted patterns is outside the check.
