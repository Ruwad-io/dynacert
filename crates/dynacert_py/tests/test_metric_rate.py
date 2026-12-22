"""PyO3 facade only, including a rejected spectral witness."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("pins,sign", [([32, 32, 32, 0], "zero"), ([32, 32, 0, 0], "positive")])
def test_cable(pins, sign):
    d = dict(task="search", edges=[[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]],
             damping=pins, level=2, bits=12)
    r = dynacert.call("metric_rate", d)
    assert r == json.loads(dynacert.call("metric_rate", json.dumps(d)))
    assert r["verdict"] == sign
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("metric_rate", d) == r
    d["certificate"]["levels"][0] = [0, 4096]
    with pytest.raises(ValueError):
        dynacert.call("metric_rate", d)


def test_rounding():
    d = dict(task="pack", edges=[[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]],
             damping=[32, 32, 0, 0], level=2, bits=8)
    r = dynacert.call("metric_rate", d)
    assert r["cover"] == [0, 1, 2] and r["lower_nats"] == "46/123"
    d.update(task="verify_pack", certificate=r["certificate"])
    assert dynacert.call("metric_rate", d) == r
    for blocks in ([], [[0, 3]], [[2, 2]], [[2, 3], [3, 2]]):
        d["certificate"] = dict(blocks=blocks)
        with pytest.raises(ValueError):
            dynacert.call("metric_rate", d)
