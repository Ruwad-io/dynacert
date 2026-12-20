"""The graph and its local witness can be checked separately."""
import json

import dynacert
import pytest


def test_infer_and_replay():
    request = {
        "active": 1, "weights": [1, "1/20"],
        "map": [[[-4, []], [4, [0, 0]], ["1/4", [1]]], [["1/5", [0]], ["1/3", [1]]]],
        "domain": [["-5/4", "5/4"], ["-1/2", "1/2"]], "shape": [5],
    }
    out = dynacert.call("transfer_graph", request)
    assert out["outcome"] == "proved" and not out["empty"]
    assert out["retained"] == [0, 4]
    assert out["edges"] == [[0, 0], [0, 1], [1, 0], [1, 1]]
    request["witness"] = out["witness"]
    assert json.loads(dynacert.call("transfer_graph", json.dumps(request))) == out
    assert dynacert.call("transfer_bound", out["witness"]) == out["report"]
    request["witness"]["edges"].pop()
    with pytest.raises(ValueError):
        dynacert.call("transfer_graph", request)


def test_empty_domain_and_neutral_contact():
    data = dict(active=1, map=[[[1, []], [1, [0]]]], weights=[1], domain=[[0, 3]], shape=[6])
    out = dynacert.call("transfer_graph", data)
    assert out["empty"] and out["exit_steps_upper"] == 6
    data.update(map=[[[1, [0]]]], shape=[2])
    out = dynacert.call("transfer_graph", data)
    assert out["outcome"] == "not_concluded"
    assert out["subdivisions"] == 0 and len(out["edges"]) == 4
    with pytest.raises(ValueError):
        dynacert.call("transfer_graph", dict(data, shape=[0]))


@pytest.mark.parametrize("factor, expected", [("1/10", "proved"), ("1/2", "not_concluded")])
def test_search_and_replay_independent_metric(factor, expected):
    d = dict(active=2, weights=[1, 1], map=[[[1, [1, 1]]], [[factor, [0]]]],
             shape=[1, 1], domain=[[-1, 1], [-1, 1]],
             inner_caps=["1/4", "1/4"], outer_metric="search")
    out = dynacert.call("transfer_graph", d)
    assert out["outcome"] == expected
    d.update(witness=out["witness"], outer_metric=out["outer_metric"])
    assert json.loads(dynacert.call("transfer_graph", json.dumps(d))) == out
    if expected == "proved":
        assert out["metric"] == "independent"
        assert out["grid_ratio"] == "2"
        d["outer_metric"] = [[2, 1]]
        assert dynacert.call("transfer_graph", d)["outcome"] == "not_concluded"
    else:
        assert "dual" in out["outer_metric"]
        d["outer_metric"] = {"dual": [0, 0, 0, 0]}
        with pytest.raises(ValueError):
            dynacert.call("transfer_graph", d)


@pytest.mark.parametrize("bias, steps, result", [
    ("0", 0, "not_concluded"),
    ("0", 2, "proved"),
    ("1/20", 16, "not_concluded"),
    ("-1/20", 16, "not_concluded"),
])
def test_secant_envelopes_and_replay(bias, steps, result):
    coefficient = "99/100" if bias == "0" else "19/20"
    d = dict(active=1, weights=[1], domain=[[-1, 1]], shape=[1], inner_caps=["1/4"],
             map=[[[coefficient, [0, 0]], [bias, []]]], outer_steps=steps,
             outer_noise="1/1000" if bias == "0" else 0)
    out = dynacert.call("transfer_graph", d)
    assert out["outcome"] == result
    assert out["secant"]["trim"] == steps and out["subdivisions"] == 0
    d.update(witness=out["witness"], outer_metric=out["outer_metric"])
    assert json.loads(dynacert.call("transfer_graph", json.dumps(d))) == out
    if result == "proved":
        assert out["secant"]["outer"] == [["97326019/100000000"]]
        assert "outer_finite_constants" in out
    else:
        assert "dual" in out["outer_metric"]
        assert "outer_finite_constants" not in out
    with pytest.raises(ValueError):
        dynacert.call("transfer_graph", dict(d, secant=out["secant"]))
    with pytest.raises(ValueError):
        dynacert.call("transfer_graph", dict(d, outer_steps=65))
