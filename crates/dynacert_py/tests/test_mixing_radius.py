"""PyO3 facade only. Replay identical JSON witnesses in the Rust core."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("limit,verdict", [(2, "inconclusive"), ("33/16", "safe")])
def test_mixing_radius(limit, verdict):
    d = dict(task="search", gain="1/2", readout=[1, 0], initial=[1, 3],
             modes=[[["3/4", "1/4"], ["1/4", "3/4"]]],
             source=[1, 1], drift=["1/3"] * 2, noise=["1/3"] * 2,
             enabled=[True, True], rating=["1/3"] * 2, limit=limit, steps=4)
    r = dynacert.call("mixing_radius", d)
    assert r == json.loads(dynacert.call("mixing_radius", json.dumps(d)))
    assert r["verdict"] == verdict
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("mixing_radius", d) == r
    d["certificate"]["bounds"][1] = "2"
    with pytest.raises(ValueError):
        dynacert.call("mixing_radius", d)


def test_cubic_frame():
    d = dict(task="search", boost=3, costs=[1] * 6,
             edges=[[i, j] for i in range(3) for j in range(3, 6)])
    r = dynacert.call("local_ports", d)
    assert r["frame"]["weighted_frame_upper"] == 3
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("local_ports", d) == r
