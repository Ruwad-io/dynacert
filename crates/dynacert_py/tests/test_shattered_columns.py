"""PyO3 transport only. Projection search and replay both run in Rust."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("data,verdict,cert", [
    ({"patterns": ["---", "+--", "-+-", "++-", "--+", "--+"], "min_columns": 2},
     "proved", {"columns": [0, 1], "extensions": [0, 1, 2, 3]}),
    ({"patterns": ["--++", "++--", "--++"], "min_columns": 2},
     "false", {"columns": [0], "extensions": [0, 1]}),
    ({"patterns": ["+-----", "-+--+-", "--+--+", "---+++"], "min_columns": 2},
     "not concluded", {"columns": [0], "extensions": [1, 0]}),
])
def test_projection_reports(data, verdict, cert):
    result = dynacert.call("shattered_columns", data)
    assert result["verdict"] == verdict
    assert result["certificate"] == cert
    assert json.loads(dynacert.call("shattered_columns", json.dumps(data))) == result
    replay = dict(data, certificate=cert)
    assert dynacert.call("shattered_columns", replay) == result
    assert json.loads(dynacert.call("shattered_columns", json.dumps(replay))) == result


def test_replay_can_improve_on_search():
    data = {"patterns": ["+-----", "-+--+-", "--+--+", "---+++"], "min_columns": 2}
    cert = {"columns": [4, 5], "extensions": [0, 1, 2, 3]}
    assert dynacert.call("shattered_columns", dict(data, certificate=cert))["verdict"] == "proved"
    for bad in [dict(cert, extensions=[1, 0, 2, 3]), dict(cert, columns=[4, 6]), None]:
        with pytest.raises(ValueError):
            dynacert.call("shattered_columns", dict(data, certificate=bad))
