# Affine descriptions of gate values

The command `gate_span` tests whether **one vector of bits** simultaneously
reproduces all the gate values through the given affine forms. An optional
target also prescribes the value of one gate.

```python
import dynacert

p = {"gates": [
    {"parents": [], "table": "1", "form": "010"},
    {"parents": [], "table": "0", "form": "001"},
    {"parents": [0, 1], "table": "0110", "form": "011"},
], "target": {"gate": 2, "bit": 0}}
report = dynacert.call("gate_span", p)
assert report["verdict"] == "false"
assert report["certificate"] == {"conflict": [0, 1, 3]}
assert dynacert.call("gate_span", dict(p, certificate=report["certificate"])) == report
p["target"]["bit"] = 1
assert dynacert.call("gate_span", p)["certificate"] == {"coefficients": "10"}
```

Rust uses `dynacert::api::call("gate_span", &data)`. CLI and PyO3 share
the same Rust implementation.

## Format

* `gates` is a nonempty array in evaluation order. Zero, one or two parent
  indices may occur. All indices start at zero and must refer to earlier
  gates. Repeated parents are allowed.
* `table` is a bit string indexed in binary order, first parent most
  significant. Constants use one bit. For instance `0010` is true only
  on the ordered pair (1,0).
* All `form` strings have the same positive length r+1. The first bit is
  a constant and the remaining r bits select positions in the parameter
  string from left to right. Take the exclusive OR of the constant and
  the selected parameter bits. There can be zero parameters.
* Optional `target` contains a gate and a numeric bit 0 or 1. It appends
  an identity gate with that constant form. Its index is the length of
  the original gate list. The original form of the selected gate remains
  in force.

## Certificates

`proved` supplies `coefficients`, a string of r bits. Replay evaluates
the forms and checks every gate equation directly. With free parameters,
any solution may be supplied. Search sets the nonpivot parameters to zero.

`false` supplies `conflict`, a strictly increasing list of at most r+1
indices. Replay starts with no equations. At each listed gate, both
the values of any parents and the required truth table bit must already
be determined by the retained equations. Until the last gate, its form
must add an independent equation when set equal to the rule bit. At the
last gate its `forced_bit` differs from its `rule_bit`. This disproves
the joint condition. If a target is present, a negative result alone does
not specify the actual circuit output. The forms themselves may fail.
There is no undecided case for this finite problem. Invalid proofs are refused.

Search evaluates the circuit in order and processes each resulting
affine equation over the two-element field. A redundant equation can
be dropped without losing any of the earlier gate values. Therefore an
inconsistency is witnessed by the independent rows so far and the
first conflicting gate. Replay of a negative certificate does not need
the other gate equations, once the input format has been validated.

The row operation is an exclusive OR of packed GMP integers using
`rug`. Each pivot cancels the leading bit. No numerical tolerances or
search limits apply. The circuit, its order and its forms are inputs.
Their relationship to any external execution must be checked separately.
