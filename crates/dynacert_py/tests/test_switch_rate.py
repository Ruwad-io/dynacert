"""PyO3 facade tests of switched diagonal rate witnesses."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("budget, exact", [("0", "5/2"), ("1/2", "1/2"), ("3/4", "0")])
def test_switch_rate(budget, exact):
    v = dict(task="search", budget=budget, checking_rate="1/2",
             modes=[dict(gains=[1], entropy=2, cost=0),
                    dict(gains=[-1], entropy=0, cost=1)])
    r = dynacert.call("switch_rate", v)
    assert r == json.loads(dynacert.call("switch_rate", json.dumps(v)))
    assert r["verdict"] == "exact" and r["lower"] == r["upper"] == exact
    v.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("switch_rate", v) == r
    v["certificate"]["lambda"] = "-1"
    with pytest.raises(ValueError):
        dynacert.call("switch_rate", v)
