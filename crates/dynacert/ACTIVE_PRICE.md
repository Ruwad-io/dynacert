# Active calibration and certified measurement prices

`active_price` takes the same JSON in Rust via `dynacert::api::call`, with
`dynacert-call active_price input.json` or via PyO3.

```python
import dynacert

request = dict(task="search", length=4, rounds=1,
               factors=[[[1, 1], [4, 4]], [[4, 4], [1, 1]]],
               experiments=[[[0, "49/100"], ["1/2", 1]]])
r = dynacert.call("active_price", request)
assert r["optimal_cost"] == "16"
assert r["without_calibration"] == "4096"
request.update(task="verify", certificate=r["certificate"])
assert dynacert.call("active_price", request) == r
```

## Model and scope

There is one fixed but unknown mode. Each experiment has one closed interval of
possible scalar replies per mode. Any sequence compatible with that same mode
is possible. Entries of experiments are indexed by experiment, then mode, then
lower and upper endpoint. Endpoints are integers or rational strings. Intervals
may overlap. The policy may stop or choose a test in response to prior outcomes
up to rounds, with repetitions allowed. There is no monetary fee for these tests.

The remaining job is to buy one guaranteed reading at every binary word of the
given positive length. The array factors is indexed by mode, setting, then binary
letter. Factors are positive unsigned 64-bit integers. A setting is fixed within
a word. Budget the product of its letter factors in the most expensive remaining
mode, then minimize over settings for that word. Do not mix modes within a product.
There are no refunds or additional mode signals. This price is added over words.

A proved result is the minimum deterministic worst-case total reservation.
For a completely unknown word function of oscillation at most L > 0 and
adversarial absolute reading error at most eta, this is exactly the acquisition
cost of a valid upper bound on its maximum with excess at most 2 eta + eps
when 0 <= eps < L. For the maximal stationary mean on the full binary shift the
same holds when eps < L / length. Along all-zero replies a missed word admits a
hidden spike. The periodic repetition of that word has frequency at least
1 / length. These statements require the stipulated instrument and query model.
The checker does not verify a physical system, a measured value or a PDE.

## Optimality witness

The integer cost of stopping at a belief is evaluated by grouping words by the
number of ones and weighting by binomial coefficients. This gives length + 1
types. For all nonempty bit masks, bit i stands for mode i. The price at each
remaining depth is the lesser of stopping and the best test's worst successor.
For any real reply, moving it to the largest lower endpoint of the surviving
intervals keeps every survivor. Thus a monotone continuation value only needs
to be maximized at finitely many left endpoints, including exact contact.

The stop array lists the no-test prices at mask minus one. In layers[t-1][mask-1]
a row is [price, selected test or null for stop, adverse replies in test order].
Test indices start at zero. To follow the policy, intersect the current mask with
the intervals containing the actual report and decrease the depth. For verification
supply the same inputs and the nested certificate. Replay recomputes all stopping
prices, checks one lower witness per action, and checks every possible endpoint
for the selected action. It accepts equally good ties. Search includes this replay.
A refusal or size limit gives no mathematical verdict.

The explicit table grows exponentially in the number of modes. The returned limits
bound modes, rounds, length and two work estimates. The latter are the number of
nonempty masks times the mode count times either (length + 1) times settings or
(rounds + 1) times tests. They limit enumeration, not the physical price.
The separate research example formalizes the four-mode distinctions and arithmetic
in Lean, not the Rust implementation or general optimality theorem.
