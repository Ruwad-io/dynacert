"""Finite and free horizon requests through the same Rust search and verifier."""
import json

import dynacert
import pytest


def request(**changes):
    return dict(
        prior=[1, 0, 0],
        letters=[[["1/2", "1/2", 0], [0, 1, 0], [0, 0, 1]]],
        readouts=[[0, 1, 0], [-1, 2, -3]],
        tolerance="1/1000",
    ) | changes


def checked(d):
    result = dynacert.call("orbit_horizon", d)
    assert result == json.loads(dynacert.call("orbit_horizon", json.dumps(d)))
    assert result.pop("search")["products"] == result["verification"]["products"]
    replay = dict(d, certificate=result["certificate"])
    assert result == dynacert.call("orbit_horizon", replay)
    return result


def test_exact_and_reusable_for_another_prior():
    d = request(horizon="5", tolerance=0)
    r = checked(d)
    assert r["verdict"] == "exact"
    assert [a["lower"] for a in r["answers"]] == ["31/32", "61/32"]
    assert r["answers"][0]["length"] == "5"
    q = dynacert.call("orbit_horizon", dict(
        d, certificate=r["certificate"], prior=[0, 0, 1], readouts=[[2, 1, -3]]))
    assert q["answers"][0]["entry"] is None
    assert q["answers"][0]["upper"] == "-3"


def test_free_horizon_and_budget_exhaustion():
    result = checked(request())
    assert result["verdict"] == "within_tolerance"
    assert result["answers"][0]["lower"] == "16383/16384"
    assert result["answers"][0]["upper"] == "1"
    result = checked(request(horizon="1208925819614629174706176", max_products=4))
    assert result["verdict"] == "bounded"
    assert result["reason"] == "product_budget"
    assert result["answers"][0]["lower"] == "3/4"
    assert result["answers"][0]["upper"] == "1"


def test_missing_product_and_invalid_data():
    d = request(horizon=2)
    d["certificate"] = checked(d)["certificate"]
    d["certificate"]["blocks"][1]["choices"].pop()
    with pytest.raises(ValueError):
        dynacert.call("orbit_horizon", d)
    for invalid in [request(tolerance=0.1), request(horizon=-1),
                    request(prior=[1, 1, -1]), request(max_products=-1)]:
        with pytest.raises(ValueError):
            dynacert.call("orbit_horizon", invalid)
