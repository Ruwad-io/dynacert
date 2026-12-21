import json

import dynacert
import pytest


def test_mode_probe():
    request = dict(task="search", modes=64, queries=8, probe_radius=1, noise="1/4")
    out = dynacert.call("mode_probe", request)
    assert out["remaining"] == 8
    assert out["normalized_squared_level"] == "1/8"
    assert out == json.loads(dynacert.call("mode_probe", json.dumps(request)))
    replay = dict(request, task="verify", certificate=out["certificate"])
    assert dynacert.call("mode_probe", replay) == out
    replay["certificate"][0]["gap"] = "1/2"
    with pytest.raises(ValueError):
        dynacert.call("mode_probe", replay)
    step = dict(request, task="run", replies=[])
    probe = dynacert.call("mode_probe", step)
    step["replies"].append(probe["coefficients"][0])
    assert 0 in dynacert.call("mode_probe", step)["candidates"]
