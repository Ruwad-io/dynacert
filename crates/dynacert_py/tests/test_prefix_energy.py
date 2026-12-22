"""Exact prefix energies through both PyO3 formats, including certificate replay."""

import json

import dynacert
import pytest


def problem(keep_rare):
    return {
        "mask": "????",
        "threshold": 1,
        "automaton": {
            "initial": 0,
            "labels": [0, 1, 2, 2, 0] if keep_rare else [0, 2, 1, 2, 0],
            "next": [[1, 2], [1, 3], [4, 2], [3, 3], [4, 4]],
        },
    }


@pytest.mark.parametrize(
    "keep,verdict,word,maximum,capital",
    [
        (True, "proved", "1111", "292/81", "33/16"),
        (False, "false", "0000", "49/81", "25/18"),
    ],
)
def test_rare_branch(keep, verdict, word, maximum, capital):
    data = problem(keep)
    reply = dynacert.call("prefix_energy", data)
    assert reply["verdict"] == verdict
    assert reply["maximum"] == maximum
    assert reply["capital"] == capital
    assert reply["certificate"]["word"] == word
    assert reply["free_count"] == "9"
    assert reply["survivor_count"] == "8"
    replay = dict(data, certificate=reply["certificate"])
    for request in [data, replay]:
        assert dynacert.call("prefix_energy", request) == reply
        assert json.loads(dynacert.call("prefix_energy", json.dumps(request))) == reply
    replay["certificate"]["upper"][4][0] = "0"
    with pytest.raises(ValueError):
        dynacert.call("prefix_energy", replay)


def test_empty_and_tie():
    data = dict(problem(True), mask="0000", threshold=0)
    out = dynacert.call("prefix_energy", data)
    assert out["verdict"] == "false" and out["maximum"] is None
    assert out["certificate"]["word"] is None
    assert dynacert.call("prefix_energy", dict(data, certificate=out["certificate"])) == out
    data.update(mask="0?1?", threshold="49/81")
    out = dynacert.call("prefix_energy", data)
    assert out["verdict"] == "proved" and out["survivor_count"] == "4"
    assert out["maximum"] == "49/81" and out["free_count"] == "9"
