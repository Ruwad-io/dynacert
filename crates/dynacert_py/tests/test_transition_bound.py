"""Facade only. Both formats use the exact Rust transition judge."""
import json

import dynacert
import pytest


def test_transition_replay():
    request = {"task": "search", "slope": 10,
               "samples": [[[0], [1], -2], [[1], [2], "2/7"], [[2], [0], 2]]}
    report = dynacert.call("transition_bound", request)
    assert report == json.loads(dynacert.call("transition_bound", json.dumps(request)))
    assert report["certificate"]["value"] == "2/21"
    request.update(task="verify", certificate=report["certificate"])
    assert dynacert.call("transition_bound", request) == report
    request["certificate"]["cycle"] = [0]
    with pytest.raises(ValueError, match="cycle"):
        dynacert.call("transition_bound", request)

def test_mwu_strict_signs():
    data = {"game": {"kind": "cost", "strategies": [2, 2], "steps": [40, 34],
                     "payoffs": [["1/2", "1/4", "7/20", "7/10"],
                                 ["1/2", "7/20", "1/4", "7/10"]]}}
    report = dynacert.call("mwu_basins", data)
    assert report == json.loads(dynacert.call("mwu_basins", json.dumps(data)))
    assert report["exceptional_graph"] == "increasing"
    data["game"]["payoffs"][0][2] = "1/2"
    assert dynacert.call("mwu_basins", data)["outcome"] == "not_concluded"


def test_timed_rate_and_transient_budget():
    d = dict(task="search", rate=1, slope=3, oscillation=1,
             samples=[[[0], [1], 1, 2], [[1], [0], 2, 1]])
    out = dynacert.call("transition_bound", d)
    assert out == json.loads(dynacert.call("transition_bound", json.dumps(d)))
    assert out["sign"] == "contact"
    assert out == dynacert.call("transition_bound", dict(d, task="verify", certificate=out["certificate"]))
    d["oscillation"] = "3/4"
    assert dynacert.call("transition_bound", d)["certificate"]["value"] == "-1/4"
    with pytest.raises(ValueError):
        dynacert.call("transition_bound", dict(d, task="verify", certificate=out["certificate"]))
