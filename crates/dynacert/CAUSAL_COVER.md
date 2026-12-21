# Optimal transcripts under causal observation

Use `dynacert::api::call("causal_cover", &request)`, the command line
`dynacert-call causal_cover input.json` or the same Rust engine via PyO3.

```python
import dynacert

request = dict(task="search", single_tags=1, double_tags=1, hold_alphabet=4,
               length=4, holds=2, probes=0, check_bits=2, messages=23)
r = dynacert.call("causal_cover", request)
assert r["verdict"] == "insufficient"
assert r["certificate"]["causal"] == "30"
assert r["certificate"]["minimum_probes"] == 1
assert dynacert.call("causal_cover", dict(request, task="verify",
                                         certificate=r["certificate"])) == r
```

Two independent unknown infinite words are available. At each step select
one mode from the public past before seeing any fresh letter.

* Read from the first word. The encoder sees a tag, either one of p unique
  letters or one of q disjoint pairs. It may pay to identify the member of
  a pair on this date only. The output is the true letter.
* Hold the first word, read one of m digits from the second and announce
  it publicly at once for safety. The output is blank.

The encoder can refine the transcript at the end. Count complete public
transcripts, including mode choices and timing. For each one allow at most
L = 2^check_bits possible output words. This also counts the worst-case
queries needed to upper bound an independent [0,1] table on those words
to additive error strictly below one. There is no per-step message cap.

All input labels are unsigned integers, p and q positive, p+2q ≤ m ≤
2^32−1, 1 ≤ n = length ≤ 2048. Holds and probes are pathwise caps between
0 and n, check_bits between 0 and 32n. The nonnegative transcript budget
messages accepts a u64 or a decimal string of at most 20000 digits.

* `full` assumes the encoder knows both words initially. `causal` and
  `fixed` give the adaptive and fixed-schedule minima as decimal strings.
  Both are null when safety and the check cap require more holds than allowed.
* `impossible` means this latter obstruction, even with unlimited messages.
  Otherwise `sufficient` or `insufficient` compares the causal count to messages.
* `minimum_holds` assumes unlimited messages at the supplied probe cap.
  `minimum_probes` uses the supplied hold and message caps, varying the probe
  cap. It is null exactly when even full knowledge exceeds the message cap.

With u = probes + check_bits, the optimal tree reads until the u-th pair,
then holds. For u = 0 it holds immediately. Its path count obeys
C(n,u) = p C(n−1,u) + 2q C(n−1,u−1) with C(n,0) = m^n and C(0,u) = 1.
The encoder probes pairs after the first check_bits pairs. Residual groups
are powers of two and pack into L-sized bins within each public history.
The count is ceil(C(n,u)/L) whenever holds ≥ max(0,n−u).
Rust evaluates exact binomial sums by first hitting time. Search uses
monotonicity and binary search. Replay recomputes counts and checks both
sides of the claimed threshold without rerunning the search. It checks
integers under this model, and does not synthesize a controller or verify
the mathematical proof.
