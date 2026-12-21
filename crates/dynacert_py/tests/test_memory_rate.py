"""PyO3 facade checks of a delayed linear observation, without a Python solver."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("private, verdict", [([1], "attainable"), ([], "impossible")])
def test_one_step_delay(private, verdict):
    d = dict(task="search", state=1, modes=[
        dict(fresh=1, next=[2], public=[], private=private, output=[2], cost=0, probes=0)
    ], rate=1, checks=0, budget=0, sensing=0)
    r = dynacert.call("memory_rate", d)
    assert r == json.loads(dynacert.call("memory_rate", json.dumps(d)))
    assert r["verdict"] == verdict
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("memory_rate", d) == r
    d["certificate"]["prices"][0] = "2"
    with pytest.raises(ValueError):
        dynacert.call("memory_rate", d)
