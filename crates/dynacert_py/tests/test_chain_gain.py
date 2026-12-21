"""Public PyO3 gateway, including singular boundaries and damaged proofs."""
import json

import dynacert
import pytest


def replay(request):
    answer = dynacert.call("chain_gain", request)
    assert answer == json.loads(dynacert.call("chain_gain", json.dumps(request)))
    query = dict(request, task="verify", certificate=answer["certificate"])
    assert dynacert.call("chain_gain", query) == answer
    return answer, query


@pytest.mark.parametrize(
    "diagonal,links,gain,minimum",
    [
        ([0], [], 0, 0),  # terminal zero
        ([1, 1, 0], [1, 0], 0, 0),  # singular block, then an isolated zero
        ([0, 1], [1], 1, 1),  # a coupled zero must be repaired
        (["-1/3", 1, 1], [0, "4/3"], "1/3", 2),
        ([0, 0], [1], 1, 2),  # two increments, PSD but singular
        ([1] * 66, [0] * 65, 1, 0),  # no word-size mask
    ],
)
def test_minimum(diagonal, links, gain, minimum):
    answer, query = replay(dict(task="search", diagonal=diagonal, links_squared=links, gain=gain))
    assert answer["verdict"] == "optimal"
    assert answer["minimum"] == minimum
    assert len(answer["certificate"]["selected"]) == minimum
    query["certificate"]["choices"][-1] = "." * (len(diagonal) + 1)
    with pytest.raises(ValueError):
        dynacert.call("chain_gain", query)


@pytest.mark.parametrize("d,links,gain,index", [([-2], [], 1, 0), ([0, 1], [1], 0, 0), ([1, 1], [5], 1, 1)])
def test_impossible(d, links, gain, index):
    answer, query = replay(dict(task="search", diagonal=d, links_squared=links, gain=gain))
    assert answer["verdict"] == "impossible"
    assert answer["certificate"] == {"blocked_at": index}
    query["certificate"]["blocked_at"] += 1
    with pytest.raises(ValueError):
        dynacert.call("chain_gain", query)


def test_minimality_and_dominance():
    _, query = replay(dict(task="search", diagonal=[2, 1], links_squared=[1], gain=1))
    proof = query["certificate"]
    for change in (
        {"selected": [0]},
        {"selected": [0, 0]},
        {"selected": [2]},
        {"selected": [1, 0]},
        {"choices": ["01", "001"]},  # for budget 1 the larger pivot uses the second site
        {"blocked_at": 0},
        {"unknown": True},
    ):
        with pytest.raises(ValueError):
            dynacert.call("chain_gain", dict(query, certificate={**proof, **change}))


@pytest.mark.parametrize(
    "change",
    [
        {"diagonal": []},
        {"diagonal": [0] * 257, "links_squared": [0] * 256},
        {"gain": -1},
        {"gain": 0.1},
        {"gain": "1/0"},
        {"gain": " 1"},
        {"gain": True},
        {"links_squared": []},
        {"links_squared": [-1]},
        {"unknown": 1},
        {"certificate": {}},
        {"task": "verify"},
    ],
)
def test_strict_input(change):
    request = dict(task="search", diagonal=[1, 2], links_squared=[0], gain=1)
    with pytest.raises(ValueError):
        dynacert.call("chain_gain", {**request, **change})
