"""Exercise the shared Rust command via both Python interfaces."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("caps, expected", [([2, 4], True), ([4, 2], False)])
def test_posterior_reach(caps, expected):
    d = dict(task="search", target=["1/4", 4], start=2, caps=caps)
    r = dynacert.call("posterior_reach", d)
    assert r == json.loads(dynacert.call("posterior_reach", json.dumps(d)))
    assert r["reachable"] is expected
    assert r["distance_lower"] == ("0" if expected else "1/2400")
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("posterior_reach", d) == r
    d["caps"].reverse()
    with pytest.raises(ValueError):
        dynacert.call("posterior_reach", d)
