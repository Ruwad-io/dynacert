"""Only the PyO3 facade. Same witnesses as the Rust tests."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("d,sign", [("99/100", "negative"), ("101/100", "positive")])
def test_modal_replay(d, sign):
    req = dict(task="search", diagonal=[d, d], channels=[[[1, 0], [0, 1]]])
    ans = dynacert.call("modal_floor", req)
    assert ans["verdict"] == sign
    assert ans == json.loads(dynacert.call("modal_floor", json.dumps(req)))
    req.update(task="verify", certificate=ans["certificate"])
    assert dynacert.call("modal_floor", req) == ans
    req["certificate"]["multipliers"][0] = 0
    with pytest.raises(ValueError):
        dynacert.call("modal_floor", req)


def test_allocation():
    d = dict(task="search", diagonal=[0, 0, -1], channels=[[[1, 0, 0], [0, 1, 0]]],
             controls=[[3, 3, 0], [0, 0, 3]])
    r = dynacert.call("modal_floor", d)
    assert r["verdict"] == "positive"
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("modal_floor", d) == r
