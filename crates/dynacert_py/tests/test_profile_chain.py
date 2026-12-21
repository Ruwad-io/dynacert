"""The Rust checker handles the search, requested digits and replay."""
import json

import dynacert
import pytest


def actual(data):
    out = dynacert.call("profile_chain", data)
    assert out == json.loads(dynacert.call("profile_chain", json.dumps(data)))
    if out["certificate"] is not None:
        replay = {**data, "certificate": out["certificate"]}
        assert dynacert.call("profile_chain", replay) == out
    return out


def test_adaptive_request():
    data = {"levels": [[2, 2], [2, 1]], "rows": [[0], [0], [1], [0, 1], [0]]}
    assert actual(data) == {
        "verdict": "not concluded", "threshold": "9", "certificate": None,
        "next": {"point": 4, "level": 1, "groups": [[0, 1]]},
    }
    data["rows"][-1].append(1)
    out = actual(data)
    assert out == {"verdict": "proved", "threshold": "9",
                   "certificate": {"groups": [[0, 1], [3]], "terminal": 4}}
    out["certificate"]["groups"][1][0] = 2
    with pytest.raises(ValueError):
        dynacert.call("profile_chain", {**data, "certificate": out["certificate"]})


def test_time_order_and_capacity():
    data = {"levels": [[2, 2], [2, 1]],
            "rows": [[0], [1], [0], [1], [0, 0], [0, 1], [1, 1], [1, 0]]}
    assert actual(data) == {"verdict": "false", "threshold": "9",
                            "certificate": {"cuts": [0, 0, 0, 0, 1, 1, 1, 1]}}
    for cuts in [[1, 0, 1], [0, 1, 1]]:
        with pytest.raises(ValueError):
            dynacert.call("profile_chain", {
                "levels": [[1, 1], [2, 1]], "rows": [[0, 1], [0, 0], [0, 0]],
                "certificate": {"cuts": cuts},
            })


def test_capacity_larger_than_word():
    out = actual({"levels": [[2**50, 1], [2**50, 1]], "rows": []})
    assert int(out["threshold"]) == 2**100 + 2**50 + 1
    with pytest.raises(ValueError):
        dynacert.call("profile_chain", {"levels": [[2, 1]], "rows": [[2]]})
