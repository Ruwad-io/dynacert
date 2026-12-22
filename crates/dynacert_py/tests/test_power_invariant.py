"""One interface and the same exact certificates as the Rust tests."""
import json
from pathlib import Path

import dynacert
import pytest


def request():
    base = Path(__file__).resolve().parents[2] / "dynacert" / "tests" / "common"
    return json.loads((base / "power.json").read_text())


def call(d):
    r = dynacert.call("power_invariant", d)
    assert r == json.loads(dynacert.call("power_invariant", json.dumps(d)))
    return r


def replay(d, r):
    c = dict(d, task="check", certificate=r["certificate"])
    c.pop("lemma", None)
    assert call(c) == r
    return c


def test_transfer_and_independent_replay():
    d = request()
    h = call(d)
    c = replay(d, h)
    assert h["upper"] == "1/4"
    assert h["verdict"] == "exact" and h["forces_integers_at_3_4"]
    lemma = h["certificate"]["lemma"]
    assert lemma == {"exponent": 26, "threshold": "1/4"}
    c["certificate"]["actions"][2]["left"] = "AY"
    with pytest.raises(ValueError):
        call(c)
    d["letters"].pop(2)
    assert call(d) == {"verdict": "unknown"}
    d.update(task="reuse", lemma=lemma)
    r = call(d)
    replay(d, r)
    assert r["verdict"] == "exact"
    assert not r["forces_integers_at_3_4"]
    d["letters"].pop()
    r = call(d)
    replay(d, r)
    assert r["verdict"] == "bounded" and r["upper"] == "1/4"


def test_rejection_and_negative_membership_have_distinct_meanings():
    d = {"task": "member", "lemma": {"exponent": 26, "threshold": "1/4"},
         "point": ["1/1024", "127/512", "1/512", "767/1024"]}
    r = call(d)
    assert r == {"verdict": "outside", "ticket": [0, 0, 1]}
    assert call(dict(d, ticket=r["ticket"])) == r
    for bad in ([0, 0, 0], [1, 1, 1], [1 << 60, 0, 0], [-1, 0, 1]):
        with pytest.raises(ValueError):
            call(dict(d, ticket=bad))
    d["point"] = [0, 0, "1/268435456", "268435455/268435456"]
    assert call(d) == {"verdict": "inside", "ticket": [1, 0, 0]}
