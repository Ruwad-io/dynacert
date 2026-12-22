"""PyO3 interface and certificate replay on the cases from the Rust integration test."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("budget,verdict", [(5, "proved"), (4, "false")])
def test_trace_cuts(budget, verdict):
    data = {"incoming": [[], [[0, 5]], [], [[2, 5]], [], [[4, 5], [0, 2]]],
            "block_limit": 3, "budget": budget}
    result = dynacert.call("trace_cuts", data)
    assert result == {
        "verdict": verdict, "minimum": 5, "blocks": 3, "crossing_cost": 2,
        "periodic_average_floor": 9,
        "certificate": {"cuts": [0, 2, 4, 6], "potential": [0, 8, 3, 8, 4, 9, 5]},
    }
    assert json.loads(dynacert.call("trace_cuts", json.dumps(data))) == result
    replay = dict(data, certificate=result["certificate"])
    assert dynacert.call("trace_cuts", replay) == result
    assert json.loads(dynacert.call("trace_cuts", json.dumps(replay))) == result
    replay["certificate"]["potential"][1] = 0
    with pytest.raises(ValueError):
        dynacert.call("trace_cuts", replay)


def test_trace_edges():
    problem = {"incoming": [[], [], [], [0, 0, [1, 7]]], "block_limit": 1,
               "block_cost": 0, "budget": 8}
    result = dynacert.call("trace_cuts", problem)
    assert result["minimum"] == 9
    assert result["verdict"] == "false"
    assert dynacert.call("trace_cuts", dict(problem, certificate=result["certificate"])) == result
    with pytest.raises(ValueError):
        dynacert.call("trace_cuts", dict(problem, incoming=[[0]]))
