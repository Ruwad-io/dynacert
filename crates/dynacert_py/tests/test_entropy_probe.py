# Binding check only. The finite graph test is implemented in Rust.
import json

import dynacert
import pytest


def test_entropy_probe():
    data = {"task": "search", "mode": "bilateral", "radius": 0, "variation": 0,
            "image_error": 0, "site_error": 0, "shadow_step": 0, "shadow_radius": 0,
            "expansivity": "1/2", "site_distance": [[0, 1], [1, 0]],
            "image_distance": [[1, 0], [0, 1]]}
    out = dynacert.call("entropy_probe", data)
    assert out == json.loads(dynacert.call("entropy_probe", json.dumps(data)))
    assert out["certificate"]["case"] == "zero_entropy"
    replay = dict(data, task="verify", certificate=out["certificate"])
    assert dynacert.call("entropy_probe", replay) == out
    replay["certificate"]["recurrent_points_upper"] = 0
    with pytest.raises(ValueError):
        dynacert.call("entropy_probe", replay)
