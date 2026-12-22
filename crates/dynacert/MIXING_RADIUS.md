# Positive mixing and private sources

Use `dynacert.call("mixing_radius", request)` or
`dynacert-call mixing_radius input.json`. All arrays use zero-based indices.
A minimal two-channel input is

```json
{"task":"search","gain":"1/2","readout":[1,0],"initial":[1,3],
 "modes":[[["3/4","1/4"],["1/4","3/4"]]],
 "source":[1,1],"drift":["1/3","1/3"],"noise":["1/3","1/3"],
 "enabled":[true,true],"rating":["1/3","1/3"],"limit":2,"steps":4}
```

## Model and conclusion

For any sequence of row-stochastic junctions M, x' = gain M x + s + u + w.
The initial vector bounds absolute coordinates at date zero. At each date
fresh private sources s, unmeasured disturbances w and sensor errors are
independently bounded in absolute value by source, drift and noise.
Each active sensor sends its local actuator a bit about its noisy s.
No plant feedback or cross-site messages are provided. Silent actuators
may use time and public modes only. The gain is strictly between 0 and 1.
Ratings U are nonnegative and 2U + noise ≤ source at every site. The
readout is a probability row d. Protect |d x| ≤ limit from date zero
through all time. This checks a given installation, without optimizing
over placements or trading instantaneous power between sites.

The optimal absolute output bound is the supremum of d z over all finite
words starting from z = initial and updating z' = gain M z + b, where b
equals source + drift minus the ratings at enabled sites. In fact applying
the opposite noisy sign times the local rating achieves this envelope.
Opposite extreme input histories force at least the same half-separation
under every strategy. Installed power is the sum of all squared ratings,
including any unused ratings.

- `safe` proves the requested bound, including equality.
- `unsafe` proves a strict excess.
- `inconclusive` leaves the comparison open. A resource error has no verdict.

Returned lower and upper values enclose the infinite-time optimum. To
replay replace task by `verify` and add the returned certificate to the
unchanged request. Exact inputs use integers or rational strings.

## Certificates

- If each matrix has identical rows, `reset` gives the exact answer
  max(d initial, d b + gain L), with L the maximum over common rows p of
  p initial and p b/(1−gain). The checker verifies the row identity.
- A `violation` word is in chronological order. Replay only needs that
  word to prove excess. The upper endpoint can then be conservative.
- Otherwise `bounds` and `word` use the entire finite tree through
  `steps`. A null word for the lower bound means the limiting floor
  min(b)/(1−gain), from scalar comparison. An empty list means date zero.
  For the upper endpoint, take the maximum of the finite observations
  and all length-steps suffixes from the constant componentwise cap
  max(max(initial), max(b)/(1−gain)). Every earlier prefix ends below
  that cap. Replay recomputes this tree. Its cost can be exponential.
  Exact contact can stay inconclusive for all depths even if the radius
  is computable to any tolerance. No subdivision is used.

Limits are 64 sites, 64 modes, 256 steps and 64 bytes per input rational
string. A tree traversal charges dimension squared per node, with a
4,000,000-unit cap. A separately supplied short violation can be checked
even if exhaustive traversal would exceed that cap.

## Optional cubic cable design in local_ports

Supply `boost` ≥ 1 as an additional rational field in the existing
`local_ports` command for a weighted simple cubic graph. The original
cover and edge-packing certificate is unchanged. The new `frame` object
reports a signed geometric quantizer and bounds on weighted bits per frame.
Only the cover objective is covered by the top-level verdict. For example
with unit costs on K3,3 and boost 1 the cover optimum is 3 and the frame
cost is bounded by 3 and 12. At boost 3 the frame optimum is also 3.

The conditional theorem uses real L² on Kirchhoff cables, lengths
[0.99,1.01], reaction (13/6)x − x³, triangular profiles
2 max(1−s/h,0)/(3h) on each incident arm with h=1/10, the same profiles
for observation and actuation, radius 0 < R ≤ 1/10 and forcing norm ≤ R/20.
Check the returned upper limits on sampling interval and sensor error
(Euclidean norm divided by R). Use the positive levels times R and their
negatives on the chosen cover only. Round magnitude up, saturate at the
last level, take a positive sign at zero and hold minus 96 times this
quantization at the port. The power bound divided by R² concerns the
simultaneous sum of squares along realizable histories. The checker
recomputes the alphabet and requirements by exact arithmetic. It checks
neither the physical hypotheses nor the PDE estimates themselves.
