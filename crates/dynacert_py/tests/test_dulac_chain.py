"""Conditional Dulac displacement estimates through the same Rust judge."""
import json

import dynacert
import pytest


def test_colliding_nodes():
    d = dict(nodes=[[2, 2]] * 4, eta="1/2", sigma=1, leading_lower="1/100",
             euler_bounds=[0, 0, 0, 0])
    r = dynacert.call("dulac_chain", d)
    assert r == json.loads(dynacert.call("dulac_chain", json.dumps(d)))
    assert r["proved"] and r["zeros_upper_with_multiplicity"] == 3
    assert r["coefficient_bounds"] == ["8", "12", "6", "1"]
    assert "euler_remainder_bounds" in r["conditional_on"]
    assert r["powered_gap"] == "1/100"


def test_equality_and_invalid_data():
    d = dict(nodes=[[0, 0], [1, 1]], eta="1/4", sigma="1/2", leading_lower=1,
             euler_bounds=["4/3", 2])
    r = dynacert.call("dulac_chain", d)
    assert not r["proved"] and r["powered_gap"] == "0"
    assert r["subdivisions"] == 0 and "zeros_upper_with_multiplicity" not in r
    with pytest.raises(ValueError):
        dynacert.call("dulac_chain", dict(d, sigma=-1))
