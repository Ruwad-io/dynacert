"""Replay a discovered certificate through the standalone rational judge."""
import json

import dynacert
import pytest


def test_discovery_and_replay():
    d = dict(
        vars=["x", "y"], inequalities=["x"], equalities=[],
        f="x^2+y^2+x*(x+y)^2", h=["x", "y"], multiplier=1,
        basis=[[0, 1], [1, 1]],
    )
    result = dynacert.call("contact_discover", d)
    assert result["outcome"] == "proved"
    assert result == json.loads(dynacert.call("contact_discover", json.dumps(d)))
    cert = result["certificate"]
    assert dynacert.call("contact_matrix", cert) == result["judge"]
    cert["f"] = "x^2+y^2"
    assert dynacert.call("contact_matrix", cert)["outcome"] == "not_concluded"
    missing = dynacert.call("contact_discover", dict(d, basis=[[0, 1]]))
    assert missing["outcome"] == "not_concluded"
    assert "certificate" not in missing
    with pytest.raises(ValueError):
        dynacert.call("contact_discover", dict(d, basis=[[2, 1]]))
    with pytest.raises(ValueError):
        dynacert.call("contact_discover", dict(d, matriix=[[1, 0], [0, 1]]))
