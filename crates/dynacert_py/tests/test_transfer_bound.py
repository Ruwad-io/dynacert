"""Exercise both Python entry formats against the same Rust certificate checker."""
import json

import dynacert
import pytest


def test_transfer_and_replay():
    request = {
        "active": 1,
        "map": [[[1, []], [-1, [0, 0]], ["1/100", [1]]], [["1/10", [0]]]],
        "boxes": [
            {"center": [0, 0], "radius": ["1/10", "1/4"], "backward": [], "error": ["1/50"]},
            {"center": [1, 0], "radius": ["1/40", "1/4"], "backward": [], "error": ["7/1000"]},
        ],
        "edges": [[0, 1], [1, 0]],
        "weights": [1, 0],
    }
    result = dynacert.call("transfer_bound", request)
    assert result == json.loads(dynacert.call("transfer_bound", json.dumps(request)))
    assert result["outcome"] == "proved"
    assert result["mean_error"] == "27/2000"
    assert result["point_error"] == "1/50"
    request["certificate"] = result["certificate"]
    assert dynacert.call("transfer_bound", request) == result
    request["certificate"]["potential"] = [0, 0]
    with pytest.raises(ValueError, match="potential"):
        dynacert.call("transfer_bound", request)


def test_refuse_projection_without_full_inclusion():
    request = {
        "active": 1,
        "map": [[["3/8", []], ["1/2", [0]], ["1/4", [1]]], [["3/4", []]]],
        "boxes": [{"center": [0, 0], "radius": [1, 1], "backward": [], "error": ["1/2"]}],
        "edges": [[0, 0]],
        "weights": [1, 0],
    }
    result = dynacert.call("transfer_bound", request)
    assert result["outcome"] == "not_concluded"
    assert result["reason"] == "outside box"
    assert "mean_error" not in result


def test_periodic_defect():
    data = dict(active=1, weights=[1], map=[[["1/2", [0]]]],
                boxes=[dict(center=[0], radius=[1], backward=[], error=[0])],
                edges=[[0, 0]], path=[["1/10"], ["1/10"]])
    r = dynacert.call("transfer_bound", data)
    assert r["path"]["periodic_extension"]
    assert r["path"]["mean_distance_upper"] == "1/10"
