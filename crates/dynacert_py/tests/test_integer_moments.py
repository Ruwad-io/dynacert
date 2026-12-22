"""PyO3 transport only. Rust checks integer counts and obstructions."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("data,verdict,outcome", [
    ({"vectors": [[2], [-3]], "total": 4}, "false", "congruence"),
    ({"vectors": [[2], [-3]], "total": 5}, "proved", "integer_contact"),
    ({"vectors": [[1, 1], [2, -1]], "total": 6}, "false", "separated"),
    ({"vectors": [[-2], [1], [2]], "total": "3",
      "certificate": {"counts": [[0, 1], [1, 2]]}}, "proved", "integer_contact"),
])
def test_integer_moments(data, verdict, outcome):
    report = dynacert.call("moment_contact", data)
    assert report["verdict"] == verdict
    assert report["outcome"] == outcome
    assert json.loads(dynacert.call("moment_contact", json.dumps(data))) == report
    replay = dict(data, certificate=report["certificate"])
    assert dynacert.call("moment_contact", replay) == report
    assert json.loads(dynacert.call("moment_contact", json.dumps(replay))) == report


def test_integer_replay_refusal():
    problem = {"vectors": [[2], [-3]], "total": 5}
    for cert in [{"counts": [[0, 2], [1, 3]]}, {"weights": [1], "modulus": 5}, None]:
        with pytest.raises(ValueError):
            dynacert.call("moment_contact", dict(problem, certificate=cert))
    assert dynacert.call("moment_contact", {"vectors": [[-2], [1], [2]], "total": 3})["verdict"] == "not_concluded"
