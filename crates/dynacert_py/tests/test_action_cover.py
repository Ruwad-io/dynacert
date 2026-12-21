"""PyO3 facade replay of the Rust register and tape bounds."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("m, verdict", [(2, "insufficient"), (3, "undetermined"),
                                        (4, "sufficient")])
def test_action_cover(m, verdict):
    v = dict(task="search", register=2, tape=2, length=2, budget=1,
             checks=3, messages=m)
    r = dynacert.call("action_cover", v)
    assert r == json.loads(dynacert.call("action_cover", json.dumps(v)))
    assert r["verdict"] == verdict
    v.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("action_cover", v) == r
    v["certificate"]["lower"] = "0"
    with pytest.raises(ValueError):
        dynacert.call("action_cover", v)
