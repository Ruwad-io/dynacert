"""Weighted local feedback, through the common Rust entry point."""
import json
import dynacert
import pytest


def test_local_ports():
    d = dict(task="search", edges=[[i, j] for i in range(3) for j in range(3, 6)],
             costs=[9, 9, 7, 5, 4, 8])
    r = dynacert.call("local_ports", d)
    assert r == json.loads(dynacert.call("local_ports", json.dumps(d)))
    assert r["lower_cost"] == r["upper_cost"] == 17
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("local_ports", d) == r
    d["certificate"]["cover"] = [3]
    with pytest.raises(ValueError):
        dynacert.call("local_ports", d)
