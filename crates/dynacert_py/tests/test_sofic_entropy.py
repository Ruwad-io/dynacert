import json

import dynacert
import pytest


def test_sofic_entropy():
    d = dict(task="search", vertices=1, source=[[0, 0, 0], [0, 0, 1]],
             relation_vertices=1, relation=[[0, 0, 0, 0], [0, 0, 1, 1]])
    out = dynacert.call("sofic_entropy", d)
    assert out["positive"]
    assert out == json.loads(dynacert.call("sofic_entropy", json.dumps(d)))
    verify = dict(d, task="verify", certificate=out["certificate"])
    assert dynacert.call("sofic_entropy", verify) == out
    verify["certificate"]["blocks"][0]["successors"][0] = []
    with pytest.raises(ValueError):
        dynacert.call("sofic_entropy", verify)
    d["relation"] += [[0, 0, 0, 1], [0, 0, 1, 0]]
    assert not dynacert.call("sofic_entropy", d)["positive"]
