"""PyO3 facade parity for a known discontinuity."""
import json
import dynacert
import pytest


def test_sofic_usc():
    d = dict(task="search", vertices=1, relation_vertices=2,
             source=[[0, 0, 0], [0, 0, 1], [0, 0, 2]],
             relation=[[0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 2, 2],
                       [1, 1, 0, 0], [1, 1, 0, 1], [1, 1, 1, 0], [1, 1, 1, 1]])
    out = dynacert.call("sofic_usc", d)
    assert not out["upper_semicontinuous"]
    assert out == json.loads(dynacert.call("sofic_usc", json.dumps(d)))
    d.update(task="verify", certificate=out["certificate"])
    assert dynacert.call("sofic_usc", d) == out
    d["certificate"]["diamond"] = None
    with pytest.raises(ValueError):
        dynacert.call("sofic_usc", d)
