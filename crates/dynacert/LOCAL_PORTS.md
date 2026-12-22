# Local sensor and actuator placement

Two commands share the same request shape. They certify combinatorial placement results under different model assumptions. Both accept `task="search"` and `task="verify"`. For replay, include the certificate from a search on the same input. Site numbers are zero based. Use integer costs and an array of undirected edges. Run `dynacert-call tree_ports input.json` or `dynacert-call local_ports input.json` with the same JSON as the binding.

## tree_ports

```python
import dynacert
d = dict(task="search", edges=[[0,1],[0,2],[0,3]], costs=[2,9,3,7])
r = dynacert.call("tree_ports", d)
assert r["cost"] == 10
assert dynacert.call("tree_ports", dict(d, task="verify",
                                      certificate=r["certificate"])) == r
```

Connected trees with 2 to 100000 vertices and prices from 0 to 1000000. The output is a minimum weighted zero forcing set. A marked vertex with exactly one unmarked neighbor can mark it. The selected sites are initially marked.

Orient disjoint covering paths. Their starts form a forcing set on a tree. Otherwise, when extension of every unfinished marked prefix stalls, point each such path to another whose unmarked vertex blocks it. Contracted paths form a tree so this requires opposite pointers on one edge, incompatible with the endpoint colors. Conversely any successful sequence gives such paths.

The certificate lists sites and three subtree lower bounds per vertex in order of vertex number, rooted at 0. The parent edge is unused, directed toward the parent or directed toward the child, in that order. The exact judge runs a queue to check forcing. It checks each lower bound against the least local cost plus child potentials with at most one incoming and one outgoing arrow. A vertex with no incoming arrow pays its site price. These inequalities imply a global lower bound by induction. The unused root value must equal the price of the supplied sites. Search and verification each take linear work and memory. A failed witness is an error.

One application is reaction x − x³ with diffusion on a tree of unit cables, also with reaction at junctions carrying masses of 3 to 8 times their degrees, or its discrete mass-weighted version. Use paired measurements and sources in the mass inner product. The shape equals one at the vertex and tapers linearly to zero at distance 1/4 on the cables. The active band below 2 includes exactly the low nodal modes. Site choice precedes calibration. For this class the robust condition on the whole mass box is zero forcing. The physical reduction, sampled control protocol and analytic error estimates are on paper.

## local_ports

```python
import dynacert
d = dict(task="search", edges=[[i,j] for i in range(3) for j in range(3,6)],
         costs=[9,9,7,5,4,8])
r = dynacert.call("local_ports", d)
assert r["verdict"] == "optimal" and r["upper_cost"] == 17
```

Simple degree-three graphs with 4 to 4096 vertices and integer prices from 1 to 1000000. Clarabel through the shared conic interface proposes a fractional vertex cover and edge weights. On bipartite components of a bipartite graph the search sweeps one shore in order of LP value. Otherwise it rounds at one half. Repair and pruning give a candidate cover. Weights are scaled down to millionths, clipped to residual site capacities, and listed in input edge order. The verifier uses only integers. It checks coverage and that total edge weight at each site is at most its price. Summing the dual weights and rounding up gives a lower bound. The cost of the supplied cover gives the upper bound. An `optimal` verdict proves equality. A `bounded` verdict gives an interval. A numerical failure to propose a witness does not decide optimality. The exact bipartite LP theorem does not guarantee success of any floating-point implementation.

The associated physical model uses unit growth, cubic dissipation, target decay exponent one, and continuous local negative feedback of gain 768. For cables of lengths 0.99 to 1.01, use Kirchhoff diffusion, no vertex mass and a normalized triangular measurement and injection on each incident star to distance 0.01. For the discrete network use diffusion 4/5 times the graph Laplacian and a single-site pair. Under these assumptions a cover is equivalent to static stabilization at the target. On paper the same optimum holds with a tariff of three times the maximum site price per bit per unit time for remote communication. The command checks placement only. It does not evaluate eigenfunctions, simulate controllers, measure physical power or assert robustness to persistent measurement noise.
