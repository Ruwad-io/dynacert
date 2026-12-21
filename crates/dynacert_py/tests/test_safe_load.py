"""One physical state, closed variance intervals, exact replay."""
import json
from fractions import Fraction
import dynacert
import pytest


def test_safe_load():
    d = dict(task="search", lower=1, upper=3, margin="1/2",
             noise="1/10", readings=8, hold=16)
    r = dynacert.call("safe_load", d)
    assert r == json.loads(dynacert.call("safe_load", json.dumps(d)))
    assert r["limit"] == "224/243"
    assert Fraction(r["hold_guarantee"]) > Fraction(r["open_loop"][1])
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("safe_load", d) == r
    d["certificate"][1][2] = "0"
    with pytest.raises(ValueError):
        dynacert.call("safe_load", d)


def test_update():
    d = dict(task="advance", lower=1, upper=3, margin="1/2",
             noise="1/10", hold=16, report="6/5")
    r = dynacert.call("safe_load", d)
    assert Fraction(r["next_load"]) > Fraction(r["hold_load"])
    d["report"] = 4
    with pytest.raises(ValueError):
        dynacert.call("safe_load", d)
