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
