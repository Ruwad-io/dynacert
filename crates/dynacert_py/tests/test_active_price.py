"""Feedback, closed observation intervals and forged optimality claims."""
import json
import dynacert
import pytest


def test_active_price():
    factors = []
    for mode in range(4):
        row = [[4, 4]] * 8
        row[2 * mode:2 * mode + 2] = [[1, 4], [4, 1]]
        factors.append(row)
    low, high = ["-1/4", "1/4"], ["3/4", "5/4"]
    request = dict(task="search", length=4, rounds=2, factors=factors,
                   experiments=[[low, low, high, high],
                                [low, high, low, low],
                                [low, low, low, high]])
    result = dynacert.call("active_price", request)
    assert result == json.loads(dynacert.call("active_price", json.dumps(request)))
    assert result["optimal_cost"] == "130"
    assert result["without_calibration"] == "4096"
    assert result["first_experiment"] == 0
    request.update(task="verify", certificate=result["certificate"])
    assert dynacert.call("active_price", request) == result
    request["certificate"]["layers"][1][-1][2][0] = "99"
    with pytest.raises(ValueError):
        dynacert.call("active_price", request)


def test_touching_bands():
    d = dict(task="search", length=4, rounds=1,
             factors=[[[1, 1], [4, 4]], [[4, 4], [1, 1]]],
             experiments=[[[0, "1/2"], ["1/2", 1]]])
    assert dynacert.call("active_price", d)["optimal_cost"] == "4096"
    d["experiments"][0][0][1] = "49/100"
    assert dynacert.call("active_price", d)["optimal_cost"] == "16"
