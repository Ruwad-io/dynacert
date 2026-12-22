"""Test transport and replay only. All cover computations run in the Rust core."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("data,verdict,minimum", [
    ({"hits": ["+-+", "-++"]}, "proved", "2/3"),
    ({"hits": ["--", "++"], "weights": ["123456789012345678901", 2]}, "false", "0"),
    ({"events": [
        {"positions": [3, 5], "table": "-++-"},
        {"positions": [5, 9], "table": "-++-"},
        {"positions": [3, 9], "table": "-++-"},
    ]}, "proved", "1/2"),
    ({"events": [{"positions": [], "table": "-"}]}, "false", "0"),
])
def test_cover_transport(data, verdict, minimum):
    r = dynacert.call("test_cover", data)
    assert r == json.loads(dynacert.call("test_cover", json.dumps(data)))
    assert r["min_hit"] == minimum
    assert r["verdict"] == verdict
    replay = dict(data, certificate=r["certificate"])
    assert dynacert.call("test_cover", replay) == r
    assert json.loads(dynacert.call("test_cover", json.dumps(replay))) == r
    with pytest.raises(ValueError):
        dynacert.call("test_cover", dict(data, certificate={"empty_row": 100}))
