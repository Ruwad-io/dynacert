"""PyO3 transport only. Rust searches and checks dated proofs."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("rules,limit,verdict,cert", [
    ([[1, 1, 0], [2, 0]], 2, "proved", {"basis": [[2, 0]]}),
    ([[1, 1, 0], [1, 0]], 2, "false", {"fired": [1, 0]}),
    ([[1, 1, 0], [2, 0]], 0, "false", {"fired": [1]}),
])
def test_span_support(rules, limit, verdict, cert):
    problem = {"vectors": ["10", "01"], "target": 1, "rules": rules, "rank_limit": limit}
    report = dynacert.call("span_support", problem)
    assert report["verdict"] == verdict
    assert report["certificate"] == cert
    assert json.loads(dynacert.call("span_support", json.dumps(problem))) == report
    replay = dict(problem, certificate=cert)
    assert dynacert.call("span_support", replay) == report
    assert json.loads(dynacert.call("span_support", json.dumps(replay))) == report


def test_span_support_refused():
    p = {"vectors": ["10", "01"], "target": 1, "rules": [[1, 1, 0], [2, 0]]}
    for cert in [{"basis": [[1, 0]]}, {"fired": [1, 0]}, {"fired": []}, None]:
        with pytest.raises(ValueError):
            dynacert.call("span_support", dict(p, certificate=cert))
