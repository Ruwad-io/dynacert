"""The discovery witness replays through the standalone rational checker."""
import json
from fractions import Fraction

import dynacert
import pytest


def test_discovery_and_replay():
    request = {
        "active": 1, "weights": [1, 0],
        "map": [[[1, []], [-1, [0, 0]], ["1/100", [1]]], [["1/10", [0]]]],
        "centers": [[0, 0], [1, 0]],
        "caps": [["1/10", "1/4"], ["1/10", "1/4"]],
        "edges": [[0, 1], [1, 0]],
    }
    result = dynacert.call("transfer_discover", request)
    assert result["outcome"] == "proved"
    assert result == json.loads(dynacert.call("transfer_discover", json.dumps(request)))
    witness = result["witness"]
    replay = dynacert.call("transfer_bound", witness)
    assert replay == result["report"]
    r0, r1 = [Fraction(b["radius"][0]) for b in witness["boxes"]]
    assert 0 < 2 * r1 < r0 <= Fraction(1, 10)
    witness["boxes"][1]["radius"][0] = str(r0)
    assert dynacert.call("transfer_bound", witness)["outcome"] == "not_concluded"


def test_neutral_orbit_is_not_a_certificate():
    data = dict(active=1, weights=[1], map=[[[1, [0]]]],
                centers=[[0]], caps=[[1]], edges=[[0, 0]])
    result = dynacert.call("transfer_discover", data)
    assert result["outcome"] == "not_concluded"
    assert result["reason"] == "unit diagonal product"
    assert result["subdivisions"] == 0
    assert "witness" not in result and "lp" not in result
    data["caps"] = [[0]]
    with pytest.raises(ValueError, match="caps"):
        dynacert.call("transfer_discover", data)


def test_fine_grid_reconstruction_and_refusal():
    request = dict(active=1, weights=[1, 1], map=[[[10**10, [1]]], []],
                   centers=[[0, 0]], caps=[[1, 1]], edges=[[0, 0]])
    result = dynacert.call("transfer_discover", request)
    assert result["outcome"] == "proved" and result["subdivisions"] == 0
    assert result == json.loads(dynacert.call("transfer_discover", json.dumps(request)))
    witness = result["witness"]
    x, y = map(Fraction, witness["boxes"][0]["radius"])
    assert 0 < 10**10 * y < x <= 1
    assert dynacert.call("transfer_bound", witness) == result["report"]
    request["map"][1] = [[1, []]]
    refusal = dynacert.call("transfer_discover", request)
    assert refusal["outcome"] == "not_concluded" and "witness" not in refusal
