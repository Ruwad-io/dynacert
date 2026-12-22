# Exact prefix energy

`prefix_energy` decides whether a surviving binary word of a fixed length has energy at least a rational threshold. The two sets of words are supplied as one deterministic automaton. The result concerns those sets only. It makes no claim that they realize the output history of a family of programs.

## Input and property

* `mask` gives the length and allowed bits of the witness. Each character is `0`, `1` or `?`. An empty mask tests the empty word.
* `automaton` gives `initial`, a table `next` of pairs of zero-based state indices in bit order, and one integer in `labels` per state. Label 0 means excluded, 1 means initially free only, and 2 means still free. Labels apply at the end of the word.
* `threshold` is a nonnegative integer or rational string.
* `certificate` is optional. Its presence requests replay without search.

For a prefix $s$ at the chosen length let $D_s$ count words with final label 1 or 2 that extend $s$. These counts ignore the mask. Write $\beta_s=(D_{s0}-D_{s1})/D_s$ for nonempty prefixes in this tree, including the root if $D_\emptyset>0$. Use zero when $D_s=0$.

A witness must match the mask and finish with label 2. Its energy is the sum of $\beta_s^2$ over its strict prefixes. Its capital is the product over these prefixes of $1+\beta_s/2$ for a zero bit and $1-\beta_s/2$ for a one bit. This corresponds to averaging the uniform split and the split proportional to the free counts at each step. The objective maximizes energy. The returned capital belongs to the displayed word.

## Example

```python
import dynacert

data = {
    "mask": "????",
    "threshold": 1,
    "automaton": {
        "initial": 0,
        "next": [[1, 2], [1, 3], [4, 2], [3, 3], [4, 4]],
        "labels": [0, 1, 2, 2, 0],
    },
}
answer = dynacert.call("prefix_energy", data)
assert answer["maximum"] == "292/81"
assert answer["certificate"]["word"] == "1111"
replay = dict(data, certificate=answer["certificate"])
assert dynacert.call("prefix_energy", replay) == answer
data["automaton"]["labels"] = [0, 2, 1, 2, 0]
assert dynacert.call("prefix_energy", data)["maximum"] == "49/81"
```

Both instances have nine free words and eight surviving words. Only the first keeps the isolated all-ones word.

## Verdict and replay

`proved` means the exact maximum is at least the threshold, including equality. `false` means it is smaller, or there are no surviving words allowed by the mask. In the empty case `maximum`, `capital` and the certificate word are null. Malformed inputs and invalid certificates are errors.

The certificate includes a `word` and a table `upper[h][state]` indexed by **remaining length**, starting at zero. Each entry is a nonnegative rational or null. A null entry certifies the absence of an allowed surviving completion. At height zero each state labeled 2 requires a finite bound. For every enabled bit leading to a finite bound one row below, the current bound must be finite and at least that bound plus the current squared imbalance. The checker recomputes counts from the automaton, checks each inequality and evaluates the word from the initial state. Its exact energy must equal the root bound. A null word requires a null root. Loose finite bounds outside the attaining path are allowed.

Search takes the larger feasible child bound plus the current cost. Ties are resolved toward zero. It checks the resulting certificate before returning. Search and replay each need a number of exact arithmetic operations proportional to the product of the number of states and one plus the mask length. Numerators, denominators and the output table can grow with the horizon.
