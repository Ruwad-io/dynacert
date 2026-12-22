"""PyO3 interface and replay only. No Python solver."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("target,expected", [(4, "relaxed"), (2, "excluded")])
def test_periodic_game(target, expected):
    d = dict(task="search", states=[[[[[1, 16, 0]]]], [[[[0, 1, 0]]]]],
             base="3/2", last=3, messages=target, budget=1)
    r = dynacert.call("branch_pressure", d)
    assert r == json.loads(dynacert.call("branch_pressure", json.dumps(d)))
    assert r["verdict"] == expected
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("branch_pressure", d) == r
    d["certificate"]["verdict"] = expected
    with pytest.raises(ValueError):
        dynacert.call("branch_pressure", d)
