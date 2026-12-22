"""PyO3 transport only. Rust checks the gates, parameters and conflict."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("bit,last,verdict,cert", [
    (1, "011", "proved", {"coefficients": "10"}),
    (0, "011", "false", {"conflict": [0, 1, 3]}),
    (1, "111", "false", {"conflict": [0, 1, 2]}),
])
def test_gate_span(bit, last, verdict, cert):
    problem = {"gates": [
        {"parents": [], "table": "1", "form": "010"},
        {"parents": [], "table": "0", "form": "001"},
        {"parents": [0, 1], "table": "0110", "form": last},
    ], "target": {"gate": 2, "bit": bit}}
    report = dynacert.call("gate_span", problem)
    assert report["verdict"] == verdict
    assert report["certificate"] == cert
    assert json.loads(dynacert.call("gate_span", json.dumps(problem))) == report
    replay = dict(problem, certificate=cert)
    assert dynacert.call("gate_span", replay) == report
    assert json.loads(dynacert.call("gate_span", json.dumps(replay))) == report


def test_gate_proof_refused():
    problem = {"gates": [{"parents": [], "table": "1", "form": "01"}]}
    for proof in [{"coefficients": "0"}, {"conflict": [0]}, None]:
        with pytest.raises(ValueError):
            dynacert.call("gate_span", dict(problem, certificate=proof))
