"""Client checks of the Rust policy comparison and its certificate format."""
import json

import dynacert
import pytest


def invoke(d):
    result = dynacert.call("belief_library", d)
    assert result == json.loads(dynacert.call("belief_library", json.dumps(d)))
    return result


def test_replay_hidden_prior_and_reject_bad_mass():
    d = dict(states=3, actions=[],
             before=dict(budget=0, supports=[[0, 1], [1, 2], [0, 2]]),
             after=dict(budget=0, supports=[[0, 1, 2]]))
    r = invoke(d)
    assert r["verdict"] == "exact" and r["lower"] == r["upper"] == "1/3"
    d["certificate"] = r["certificate"]
    assert invoke(d) == r
    d["certificate"]["prior"][0] = 0
    with pytest.raises(ValueError):
        invoke(d)


def test_second_noisy_signal():
    a = dict(cost=1, signals=[[["3/4", 0], [0, "1/4"]],
                              [["1/4", 0], [0, "3/4"]]])
    d = dict(states=2, actions=[a],
             before=dict(budget=1, supports=[[0], [1]]),
             after=dict(budget=2, supports=[[0], [1]]))
    r = invoke(d)
    assert r["verdict"] == "exact" and r["lower"] == "3/32"
    assert r["after"]["score"] == "27/32"
    d["certificate"] = r["certificate"]
    assert invoke(d) == r


def test_discovery_transfers_across_probabilities_and_rejects_bad_rules():
    d = dict(task="discover", states=3, safe=[0, 1],
             actions=[dict(cost=1, signals=[[[1, 0, 0], ["1/2", 0, "1/2"], [0, 0, 1]]])])
    r = invoke(d)
    assert r["verdict"] == "complete"
    d["library"] = r["library"]
    assert invoke(dict(d, task="verify"))["verdict"] == "valid_rules"
    d["actions"][0]["signals"][0][1] = ["1/4", 0, "3/4"]
    v = dict(d, task="safety", prior=[0, 1, 0], horizon=1)
    b = invoke(v)
    assert b["all_priors_exact"] and b["lower"] == b["upper"] == "1/4"
    assert invoke(dict(v, certificate=b["comparison"]["certificate"])) == b
    d["library"][0]["support"].append(1)
    with pytest.raises(ValueError):
        invoke(dict(d, task="verify"))


def test_eventual_safety_uses_a_global_bellman_test():
    d = dict(task="eventual", states=3, safe=[0, 2], prior=[1, 0, 0],
             actions=[dict(cost=1, signals=[[[0, 1, 0], [0, 0, 1], [0, 0, 1]]])])
    r = invoke(dict(d, horizon=0))
    assert r["at_prior"]["first"] == r["at_prior"]["second"] == "0"
    assert r["verdict"] == "bounded" and r["comparison"]["upper"] == "1"
    r = invoke(dict(d, horizon=2))
    assert r["all_priors_exact"] and r["lower"] == r["upper"] == "1"
    assert invoke(dict(d, task="safety", horizon=2))["upper"] == "0"
