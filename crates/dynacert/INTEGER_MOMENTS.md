# Integer totals for moment_contact

The optional positive integer `total` uses the existing `moment_contact`
command with a different property. For an explicit nonempty matrix of
integer row vectors, are there nonnegative **integer** multiplicities
with that total and with every weighted column sum zero? Without
`total` the existing rational optimization and its certificates are
unchanged.

```python
dynacert.call("moment_contact", {"vectors": [[2], [-3]], "total": 4})
dynacert.call("moment_contact", {"vectors": [[2], [-3]], "total": 5})
```

At total 4 the answer is `false` by a congruence modulo 5. At total 5
there is an integer contact, with counts 3 and 2. The real defect is
zero in both examples if the mass requirement is dropped.

## Replay

Supply exactly one of these `certificate` values. Row indices start
at zero and all integer counts may be decimal strings.

* `{"counts":[[0,"3"],[1,"2"]]}` proves integer contact at total 5.
  Give distinct increasing row indices with positive counts. Replay
  sums only the selected rows after input validation.
* `{"weights":["1"],"modulus":"5"}` rules out total 4. All weights must
  be integers, and the modulus must exceed one. The inner products must
  have one common residue whose product with the total is nonzero
  modulo the same number.
* `{"weights":["1","1/2"]}` rules out any positive total for the rows
  `[[1,1],[2,-1]]`. Without a modulus the weights may be rational. Each
  inner product must be strictly positive.

A successful count proof gives `proved` with `integer_contact`.
A congruence or strict separation gives `false` with `congruence` or
`separated`. Malformed input and invalid certificates are refused.
Replay uses only exact GMP arithmetic. It never runs the proposer.

## Discovery and support

The proposer tries a zero row, then the common residue from the gcd of
the differences in a column, then the original real proposer. A strict
real separator proves impossibility. A real contact only supplies counts
when multiplying its verified probabilities by the prescribed mass
makes every count integral. Failure to find a certificate returns
`not_concluded`. For example `[[-2],[1],[2]]` at total 3 can be replayed
with counts 1 and 2 on the first two rows even though the law on the two
extreme rows cannot be scaled to that total.

For total N orient each column so its smallest entry is at least -a,
where a is the smaller of the positive and negative excursions from 0.
After adding a to the oriented entries the target is N times a. Add
a column of ones for the mass. In a representation of minimum support
all sums of subsets of those rows are different. Otherwise transferring
the smallest count on one side of a difference of two equal sums
would remove at least one row. All these sums lie in the box from 0 to
the augmented target. The sum of the binary lengths of the target
coordinates, with length 0 for zero, is therefore a `support_bound` for
some representation. The report indicates whether the supplied counts
are `within_bound`. It does not claim that they minimize the support.
A dense exact law is accepted even if a shorter one exists.
