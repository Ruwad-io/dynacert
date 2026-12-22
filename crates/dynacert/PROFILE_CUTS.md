# Ordered cuts with unknown label maps and errors

`profile_cuts` certifies the exact worst-case number of disjoint equal-label pairs across each internal cut of a line. The line has $p\ge1$ positions numbered from 0. A cut $j$ has the first $j$ positions on its left and the remaining $p-j$ on its right, with $1\le j<p$.

## Input and property

* `profiles` is a nonempty array. Each entry supplies `labels`, a nonempty array of unsigned 64-bit integers of the same length across entries, and `errors`, a nonnegative integer $e_i$.
* `min_pairs` is a positive integer $b$. Both counts also accept decimal strings.
* `certificate` is optional. Its presence requests replay without search.

The actual labels can be obtained from **any one** input row by applying any map to its labels, then changing at most $e_i$ positions arbitrarily. The target alphabet can contain at least two symbols. Maps need neither be known nor injective.

For row $i$ and cut $j$, let $L_{ic},R_{ic}$ count occurrences of label $c$ on each side. The maximum number of disjoint crossing pairs of the same label is $E_i(j)=\sum_c\min(L_{ic},R_{ic})$. A label map preserves any such matching. Each changed position can destroy at most one pair. This gives
$$
          G(j)=\min_i \max(0,E_i(j)-e_i).
$$
The bound is attained for each cut separately. Map each class to the side where its count is largest, breaking ties arbitrarily. Exactly $E_i(j)$ positions are then on the wrong side. Change up to $e_i$ of them to the correct side. Every crossing pair of equal labels uses at least one remaining mistake. The attaining map can depend on the cut. For a fixed actual profile, at least $G(j)$ pairs exist at every cut simultaneously.

## Output and certificate

`guaranteed[j-1]` is $G(j)$. The array `cuts` contains all $j$ with $G(j)\ge b$. Verdict `proved` means this array is nonempty and `false` means it is empty, including a one-position line. Malformed inputs and invalid certificates are rejected. The verdict concerns the specified rows and allowances only.

`certificate.partners` contains one array for each row. Within each label class, pair the first occurrence with the last, the second with the next to last, and so on. The middle occurrence of an odd class maps to itself. For any cut, exactly $\min(L_{ic},R_{ic})$ pairs of this class cross. The checker verifies a label-preserving involution that is strictly decreasing within each class. It counts open pairs in a single sweep and subtracts the allowed errors. Search and replay each take $O(p\sum_i\log(C_i+1))$ time using ordered maps, with $C_i$ distinct labels in row $i$. The certificate contains one index per input label.

`lower_bound` is a general lower bound on the number of cuts in the answer. Put $r_i=e_i+b-1$. The bound is
$$
       \max(0,p-1-2\max_i r_i-\sum_i(C_i-1)(2r_i+1)).
$$
For each row, the labels with a strict majority on the left form an increasing chain of sets. Their total population changes at most $C_i$ times. At any failing cut for that row, this population differs from $j$ by at most $r_i$. The interior populations contribute at most $C_i-1$ intervals, and the endpoints 0 and $p$ are shared by all rows.

## Example

```python
import dynacert

data = {
    "profiles": [
        {"labels": [0, 0, 0, 1, 1, 1, 1, 1, 1, 1], "errors": 1},
        {"labels": [0, 0, 0, 0, 0, 0, 1, 1, 1, 1], "errors": 1},
    ],
    "min_pairs": 1,
}
out = dynacert.call("profile_cuts", data)
assert out["cuts"] == [8] and out["lower_bound"] == 1
assert dynacert.call("profile_cuts", dict(data, certificate=out["certificate"])) == out
for profile in data["profiles"]:
    profile["labels"].pop()
assert dynacert.call("profile_cuts", data)["verdict"] == "false"
```
