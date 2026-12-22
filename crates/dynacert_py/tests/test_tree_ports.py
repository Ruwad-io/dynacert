"""Cross the PyO3 boundary for a weighted star and an invalid witness."""
import json
import dynacert
import pytest


def test_tree_ports():
    d = dict(task="search", edges=[[0, 1], [0, 2], [0, 3]], costs=[2, 9, 3, 7])
    r = dynacert.call("tree_ports", d)
    assert r == json.loads(dynacert.call("tree_ports", json.dumps(d)))
    assert r["cost"] == 10
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("tree_ports", d) == r
    d["certificate"]["sites"] = [0, 2]
    with pytest.raises(ValueError):
        dynacert.call("tree_ports", d)
