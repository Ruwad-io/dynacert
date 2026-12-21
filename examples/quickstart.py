"""Three small proofs with dynacert, on systems that do not come from any paper.

Run after installing the Python module (see README.md):

    python examples/quickstart.py

Every answer below is a proof, not a numerical impression: the floating-point layers only propose candidates and
an exact judge (rationals or outward-rounded intervals) accepts or refuses them.
"""
from fractions import Fraction

import dynacert

# A polynomial is a list of monomials [[exponents of x], [exponents of the parameters], "rational coefficient"].


def problem(field):
    """A polynomial vector field on R^n with no parameters."""
    return {"format": "problem/1", "n": len(field), "parameters": [], "box": [], "field": field, "domain": "R^n"}


# 1. Positivity on a box. Bernstein bounds give an exact lower bound of p = x^2 - x y + y^2 + 1/10 on [-1, 1]^2.
#    A positive lower bound proves p > 0 on the whole box.
p = {"deg": [2, 2], "monomials": [[[0, 0], "1/10"], [[2, 0], "1"], [[1, 1], "-1"], [[0, 2], "1"]]}
low = dynacert.call("min", {"polys": [p], "cells": [[["-1", "1"], ["-1", "1"]]], "depth": 4})["min"]
print(f"1. x^2 - xy + y^2 + 1/10 >= {low} on [-1, 1]^2")
assert Fraction(low) > 0

# 2. No periodic orbit. For the strong focus x' = -x - y - x^3 - x y^2, y' = x - y - y^3 - x^2 y, the function
#    V = -(x^2 + y^2) is a certified Lyapunov-type barrier outside a small hole around the origin.
focus = problem([
    [[[1, 0], [], "-1"], [[0, 1], [], "-1"], [[3, 0], [], "-1"], [[1, 2], [], "-1"]],
    [[[1, 0], [], "1"], [[0, 1], [], "-1"], [[0, 3], [], "-1"], [[2, 1], [], "-1"]],
])
hole = [[["-1/4", "1/4"], ["-1/4", "1/4"]]]
v = [[[2, 0], [], "-1"], [[0, 2], [], "-1"]]
verdict = dynacert.call("exclusion_judge", {"problem": focus, "holes": hole, "kappa": "0", "V": v})["outcome"]
print(f"2. strong focus, no periodic orbit outside the hole: {verdict}")
assert verdict == "proved"

# 3. The judge refuses a false claim. The Van der Pol oscillator x' = y, y' = -x + (1 - x^2) y has a limit cycle,
#    so the same kind of certificate must never be accepted.
vdp = problem([[[[0, 1], [], "1"]], [[[1, 0], [], "-1"], [[0, 1], [], "1"], [[2, 1], [], "-1"]]])
verdict = dynacert.call("exclusion_judge", {"problem": vdp, "holes": hole, "kappa": "0", "V": v})["outcome"]
print(f"3. Van der Pol, same claim: {verdict} (a limit cycle exists, so it is never proved)")
assert verdict != "proved"

print(f"{len(dynacert.commands())} commands available; see docs/COMMANDS.md")
