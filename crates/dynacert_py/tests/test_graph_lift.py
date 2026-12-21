import json

import dynacert
import pytest


def test_graph_lift():
    model = {"map": [[0, [[1, "1/4"]]], [0, [[0, "1/4"]]]],
             "resolution": "1/4", "tolerance": "1/16"}
    sites = dynacert.call("graph_lift", dict(model, task="sites"))
    assert sites["sites"] == [["0", "0"]]
    request = dict(model, task="search", noise="1/16", slope=2, readings=[1])
    out = dynacert.call("graph_lift", request)
    assert out == json.loads(dynacert.call("graph_lift", json.dumps(request)))
    assert out["lower"] == "1/16"
    assert out["explicit_slope"] == "11/8"
    replay = dict(request, task="verify", certificate=out["certificate"])
    assert dynacert.call("graph_lift", replay) == out
    replay["certificate"]["cycle"] = [5]
    with pytest.raises(ValueError):
        dynacert.call("graph_lift", replay)
