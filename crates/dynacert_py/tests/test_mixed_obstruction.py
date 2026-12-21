"""PyO3 facade parity and malformed witness regression."""
import json
import dynacert
import pytest


def test_mixed_obstruction():
    request = dict(task="verify", slope=1, radius=2, target="3/2",
                   samples=[[[0], [1], 0, [1, 0]], [[1], [2], 0, [1, 0]],
                            [[2], [2], -1, [0, 1]]],
                   certificate=[dict(indices=[0, 1], mass="1/2"),
                                dict(indices=[2], mass="1/2")])
    out = dynacert.call("mixed_obstruction", request)
    assert out == json.loads(dynacert.call("mixed_obstruction", json.dumps(request)))
    assert (out["verdict"], out["base"], out["radius_term_squared"]) == ("refuted", "0", "2")
    request["certificate"][0]["mass"] = "1/3"
    with pytest.raises(ValueError):
        dynacert.call("mixed_obstruction", request)
