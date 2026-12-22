"""The Rust kernel alone computes the certificates and their checks."""
import json

import dynacert
import pytest


def invoke(d):
    r = dynacert.call("invariant_lemma", d)
    assert r == json.loads(dynacert.call("invariant_lemma", json.dumps(d)))
    return r


def test_discovery_and_reuse():
    d = dict(task="learn", goal=[2, -1, 0],
             modes=[[[1, "3/8", "1/8"], [1, "1/8", "3/8"]]])
    lem = invoke(d)["lemma"]
    assert lem["upper"] == ["4/5", "0", "0"]
    d.update(task="solve", initial=[0, 4], library=[lem],
             modes=[[[1, "1/4", "1/4"], [1, "1/4", "1/4"]],
                    [[1, "7/16", "1/16"], [1, "1/16", "7/16"]]])
    r = invoke(d)
    assert r["verdict"] == "safe" and r["source"] == {"library": 0}
    assert r["search"]["intervals"] == 0
    d.pop("library")
    d.update(task="verify", certificate=r["certificate"])
    assert invoke(d)["verdict"] == "safe"
    d["modes"][1] = [[1, "1/8", "3/8"], [1, "3/8", "1/8"]]
    with pytest.raises(ValueError):
        invoke(d)
    d.pop("certificate")
    d.update(task="solve", library=[lem])
    r = invoke(d)
    assert r["verdict"] == "violated"
    assert r["certificate"]["word"] == [1]


@pytest.mark.parametrize("x,verdict", [([1, 1], "safe"), ([1, 2], "violated")])
def test_algebraic(x, verdict):
    d = dict(task="solve", initial=x, goal=[0, 1, 0],
             modes=[[[0, "3/64", "2/64"], [0, "4/64", "3/64"]],
                    [[0, "3/64", "-2/64"], [0, "-4/64", "3/64"]]])
    r = invoke(d)
    assert r["verdict"] == verdict
    d.update(task="verify", certificate=r["certificate"])
    assert invoke(d)["verdict"] == verdict
    if verdict == "safe":
        assert r["certificate"]["lemma"]["upper"][1] != "0"
        d["certificate"]["lemma"]["upper"] = ["1", "0", "0"]
        with pytest.raises(ValueError):
            invoke(d)


def test_refutation_by_exhaustion():
    d = dict(task="solve", initial=[1], goal=[0, 1],
             modes=[[["-1/1099511627776", 1]]])
    r = invoke(d)
    assert r["verdict"] == "violated"
    assert r["certificate"] == {"exhaustion": True}
    d.update(task="verify", certificate=r["certificate"], modes=[[[0, 1]]])
    with pytest.raises(ValueError):
        invoke(d)
