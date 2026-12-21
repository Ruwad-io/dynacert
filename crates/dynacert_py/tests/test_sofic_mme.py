"""Transitive for the full group, with two distinct maximal measures."""
import json
import dynacert
import pytest


def test_sofic_mme():
    d = dict(task="search", vertices=2, relation_vertices=1,
             source=[[0, 0, 0], [0, 1, 1], [1, 1, 1]],
             relation=[[0, 0, 0, 0], [0, 0, 1, 1]])
    out = dynacert.call("sofic_mme", d)
    assert out["ergodic_mme_count"] == 2 and not out["unique"]
    assert out == json.loads(dynacert.call("sofic_mme", json.dumps(d)))
    d.update(task="verify", certificate=out["certificate"])
    assert dynacert.call("sofic_mme", d) == out
    d["certificate"]["covers"] = []
    with pytest.raises(ValueError):
        dynacert.call("sofic_mme", d)
