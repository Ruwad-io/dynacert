"""Cross the PyO3 boundary for exact power and public scheduling."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("name,request_data,verdict", [
    ("box_power", dict(matrix=[[1]], radii=[2], drift=[1], noise=[0],
                       bits=[1], cap=[1], prices=[2]), "exact"),
    ("bus_guard", dict(sites=[dict(growth=1, drift=1, actuation=1, error=1,
                                   radius=r) for r in ["7/2","9/2","17/2"]]), "impossible"),
])
def test_resources(name, request_data, verdict):
    d = dict(request_data, task="search")
    r = dynacert.call(name, d)
    assert r == json.loads(dynacert.call(name, json.dumps(d)))
    assert r["verdict"] == verdict
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call(name, d) == r
    d["certificate"] = {}
    with pytest.raises(ValueError):
        dynacert.call(name, d)
