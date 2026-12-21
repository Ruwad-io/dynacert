"""Replay nonlinear record certificates through both PyO3 formats."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("eq, nu, cutoff", [("ks", "303/2500", 1200), ("ns2", 1, 128)])
@pytest.mark.parametrize("retain, verdict", [(1, "undetermined"), ("1/4", "sufficient")])
def test_fluid_tail(eq, nu, cutoff, retain, verdict):
    v = dict(task="search", equation=eq, viscosity=nu, cutoff=cutoff, radius=1,
             tube=2, step_scale="1/24", forcing=1, offset="1/8", retain=retain,
             noise=1, prefix=8, tolerance="1/100")
    r = dynacert.call("fluid_tail", v)
    assert r == json.loads(dynacert.call("fluid_tail", json.dumps(v)))
    assert r["verdict"] == verdict
    v.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("fluid_tail", v) == r
    v["certificate"]["high_gain"] = "0"
    with pytest.raises(ValueError):
        dynacert.call("fluid_tail", v)
