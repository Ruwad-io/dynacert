"""Tests of the Python front end: JSON in, JSON out, refusal = ValueError."""
import json

import pytest

import dynacert

LP = {
    "n_rows": 3,
    "n_base": 2,
    "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
    "psi": [0.0, 0.0, 0.0],
    "c": 0.0,
    "form": "margin",
}


def test_commands():
    c = dynacert.commands()
    assert "lp" in c and "verify" in c
    assert "learning_cover" in c and "poly_cover" in c
    assert len(c) == len(set(c))


def test_unknown_command_refused():
    with pytest.raises(ValueError, match="unknown command"):
        dynacert.call("unknown", "{}")


def test_unreadable_json_refused():
    with pytest.raises(ValueError, match="INPUT REFUSED|unreadable JSON"):
        dynacert.call("lp", "{not json")


def test_lp_returns_a_dual():
    r = json.loads(dynacert.call("lp", json.dumps(LP)))
    assert len(r["dual"]) == 3
    assert all(y >= -1e-9 for y in r["dual"])


def test_old_french_names_still_accepted():
    old = {"n_lignes": 3, "n_base": 2, "l": LP["l"], "psi": LP["psi"], "c": 0.0, "forme": "marge"}
    r = json.loads(dynacert.call("lp", json.dumps(old)))
    assert len(r["dual"]) == 3


def test_shooting_barrier_replay():
    for mu, n in [("15241877/100000000", 0), ("15241878/100000000", 1)]:
        data = {"family": "shifted", "a": "3/5", "b": "5/4", "mu": mu}
        r = json.loads(dynacert.call("shooting", json.dumps(data)))
        assert r["cycles"] == n
        data["proof"] = r["proof"]
        replay = json.loads(dynacert.call("shooting", json.dumps(data)))
        assert replay["proof"] == r["proof"] and replay["cycles"] == n
        data["proof"]["controls"][0] = 0
        assert json.loads(dynacert.call("shooting", json.dumps(data)))["status"] == "not_concluded"


def test_shooting_exact_endpoint():
    shape = {"family": "shifted", "a": "19/40", "b": 3}
    r = json.loads(dynacert.call("shooting", json.dumps(dict(shape, task="threshold"))))
    assert r["exact"] and r["lo"] == r["hi"] == "1/9"
    point = dict(shape, mu=r["lo"], proof=r["lower"]["proof"])
    assert json.loads(dynacert.call("shooting", json.dumps(point)))["position"] == "equal"
    point["proof"]["right_order"] = 2
    assert json.loads(dynacert.call("shooting", json.dumps(point)))["status"] == "not_concluded"


@pytest.mark.parametrize("lower, attracts", [("-1", False), ("-3/4", True)])
def test_periodic_uniform_attraction(lower, attracts):
    family = {"dim": 1, "params": [[lower, "-1/2"]], "components": [[[[1, 1], 1]]]}
    request = {"task": "periodic", "period": 1, "family": family}
    result = json.loads(dynacert.call("poly_cover", json.dumps(request)))
    assert result["proved"] is True
    assert result["attracting_proved"] is attracts
    assert result["boxes"][0]["attracting_proved"] is attracts
    assert result["boxes"][0]["krawczyk_ratio"] < 1
    with pytest.raises(ValueError, match="split_depth"):
        dynacert.call("poly_cover", json.dumps(dict(request, split_depth=-1)))


def test_identity_game_cannot_claim_chaos_with_an_empty_covering_test():
    request = {
        "task": "verify",
        "game": {"strategies": [2], "steps": [1], "payoffs": [[0, 0]]},
        "edges": [[0, 0], [0, 1], [1, 0], [1, 1]],
        "charts": [
            {"c": [0], "m": [[1]], "u": 0, "fibre": 1},
            {"c": [4], "m": [[1]], "u": 0, "fibre": 1},
        ],
    }
    with pytest.raises(ValueError, match="fibre"):
        dynacert.call("learning_cover", json.dumps(request))
    for chart in request["charts"]:
        chart["fibre"] = 0
    result = json.loads(dynacert.call("learning_cover", json.dumps(request)))
    assert result["proved"] is False
    assert result["report"]["rho_min"] == "2"
    assert result["report"]["entropy_lower_bound"] == 0
