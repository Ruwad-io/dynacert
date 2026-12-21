"""Exercise the Rust record simulator bound via both binding formats."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("model, diag", [
    ("classical", ("9/25", "16/25")), ("qubit", ("3/5", "4/5"))])
def test_record_tail(model, diag):
    a, b = diag
    probe = [[[a, 0], [0, b]], [[b, 0], [0, a]]]
    d = dict(model=model, task="search", actions=[probe], steps=2)
    r = dynacert.call("record_tail", d)
    assert r == json.loads(dynacert.call("record_tail", json.dumps(d)))
    assert r["tv_squared_upper"] == "82944/390625"
    v = dict(d, task="verify", certificate=r["certificate"])
    assert dynacert.call("record_tail", v) == r
    v["certificate"]["rates"][0] = "1"
    with pytest.raises(ValueError):
        dynacert.call("record_tail", v)
    d["actions"].append([[[0, 1], [1, 0]]])
    assert dynacert.call("record_tail", d)["verdict"] == "delay"
