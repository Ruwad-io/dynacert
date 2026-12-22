# Compressed stochastic experiments

Use `dynacert.call("power_probe", request)` in Python, `dynacert::api::call("power_probe", &request)` in Rust, or `dynacert-call power_probe request.json`. All three interfaces execute the same Rust code. The returned intervals have exact rational endpoints.

## Ask one question about a hidden transition rate

The experiment uses the four stochastic actions of [power_invariant](POWER_INVARIANT.md) with threshold parameter 1/4 and rate 2⁻ᴺ. Start at state 3 and read the probability of state 0. The entry at position zero in `labels` concerns N = 26, the next concerns 27, and so on through M. A sign of zero leaves a rate unconstrained. The optional `tail` sets the desired sign for every N > M and defaults to zero. At least one requested sign is needed.

```python
import dynacert

request = {"labels": [-1, 1, 1, -1, 0, 1, -1], "tail": 1}
plan = dynacert.call("power_probe", dict(request, task="plan"))
check = dynacert.call("power_probe", dict(
    request, task="check", certificate=plan["certificate"]))
assert check["verdict"] == "separated"
assert check == dynacert.call("power_probe", dict(request, task="learn"))
print(check["length"], check["guaranteed_gap"])
```

- `plan` proposes a compressed experiment by a fixed integer convolution and returns `planned`. No probability comparison has been verified yet.
- `check` replays the supplied experiment against the actual transition matrices. It accepts plans independent of the proposal algorithm. `learn` runs both phases.
- `separated` proves that for every requested sign s, the probability P on that rate satisfies **s · orientation · (P − 7/4112) ≥ 1/160000**. The word length is strictly below 77 · 2ᴹ. A sign is a statement about a probability. A single random observation can still be wrong.
- `unknown` means the supplied plan did not establish the requested inequalities. It gives no impossibility conclusion. Malformed inputs, overlong words and quota violations are errors.
- `value` with `certificate` and `exponent` returns the interval for the raw probability of this word. Use an integer from 26 through 1024, or the string `"limit"` for rate zero. This task does not use a label or reverse the probability when orientation is negative.

Each stage is a pair [a, L]. Initialize S = 0 once. For L steps use the one block if S < a and the zero block otherwise, then set S = (S − a) mod 40000. Preserve S across stages. The zero block is 257 repetitions of YAAXAXB, the one block is 256 repetitions of YAXAXB. Append one Y. Counts in the output are decimal strings.

The checker evaluates the finite labels separately with M + 40 fractional bits. When a tail is requested it checks N = M+1 through M+35, then handles every N ≥ M+36 by computing the limit at rate zero. Each matrix has row-sum derivative norm ≤ 3 on [0,2⁻²⁶]. Telescoping the product changes the final probability by at most 3 times the word length times 2⁻⁽ᴹ⁺³⁶⁾. The last interval includes that allowance. The bit precision for a standalone `value` query is the bit length of the word length plus 40.

## Replay two arbitrary actions

The general `product` task uses the two given row-stochastic matrices as individual zero and one blocks. There is no final Y. Inputs use exact integers or rational strings, with distinct zero-based accepting states.

```python
r = dynacert.call("power_probe", {
    "task": "product", "prior": [1, 0], "accepting": [1],
    "letters": [[[1, 0], [0, 1]], [[0, 1], [1, 0]]],
    "modulus": 2, "start": 0,
    "stages": [[1, "1000000000000000000000000000000000000001"]]
})
assert r["probability"] == {"lower": "1", "upper": "1"}
```

For modulus q and initial state S in [0,q), put b = q − 1 − S. For a stage of length L and increment a in [0,q], there are k = floor((La+b)/q) ones. Their one-based positions are ceil((iq−b)/a) for i = 1,…,k. The gaps between consecutive positions have length floor(q/a)−1 or floor(q/a). The choices of gap sizes follow the same rule with parameters (k−1, q mod a, (q−b−1) mod a, a) in the order (length, increment, complementary phase, modulus). Prefix and suffix zero counts are floor((q−b−1)/a) and floor(((La+b) mod q)/a). The constant cases k = 0 or k = L are handled before division by a. This is Euclidean recursion for a mechanical word, with binary powering for repetitions. It respects the order of noncommuting matrices.

For p fractional bits, each stored entry is a nonnegative integer divided by 2ᵖ. Round each input matrix and each matrix product down entrywise, after summing each dot product. Induction on the product tree shows that the resulting matrix lies below the true matrix. The exact initial distribution is applied to this lower matrix. Sum the entries in the event for a lower bound. Subtract the sum outside the event from one for an upper bound. The lost row mass adds under products, with at most d · 2⁻ᵖ lost at each rounding in dimension d. Unfolding reused powers gives l leaves and l−1 products for l > 0. The interval width is at most d(2l−1) · 2⁻ᵖ. The empty product is exact. Generic replay sets p = 65 + bits(d) + bits(l), so the width is below 2⁻⁶⁴.

## Scope and input limits

The generic replay accepts up to 12 states, two actions, q from 1 through 10⁹, coefficient strings of at most 512 bytes and common denominator scales of at most 8192 bits per table or prior. There are at most 1024 stages, with nonnegative counts of at most 4096 bits and input strings of at most 4096 bytes. The survey supports M ≤ 1024, or M ≤ 989 for a nonzero tail. A standalone experiment has length at most 77 · 2¹⁰²⁴. For each stage charge 1 + bits(q)² + bits(L). The sum times d³ must be at most 16,000,000 for generic replay. For a survey check, the sum times the number of evaluations must be at most 8,000,000. These are input quotas, not mathematical obstructions. A proposal may exceed the checking quota.

The mathematical filter and its margin have separate Lean proofs. The Rust implementation, Euclidean recurrence and directed rounding are tested independently. The executable does not invoke Lean or claim a verified compiler. The literal-word tests cover all phases and increments for q from 1 through 15 for lengths through 3q+1. Integration tests also cover negative labels, unrequested entries, unlimited tails, arbitrary supplied plans, huge exponents and noncommuting actions.
