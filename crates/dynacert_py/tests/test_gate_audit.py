"""Transport and replay. The actual probe strategy is shared with the Rust API."""

import json

import dynacert
import pytest


def test_audit_transcript():
    puzzle = {"gates": [
        {"parents": [], "table": "1"},
        {"parents": [], "table": "1"},
        {"parents": [0, 1], "table": "0001"},
    ], "claims": "110"}
    report = dynacert.call("gate_audit", puzzle)
    assert report == json.loads(dynacert.call("gate_audit", json.dumps(puzzle)))
    assert report["certificate"] == {"gate": 2}
    assert report["verdict"] == "false"
    claims = ["?"] * 3
    for gate in report["search"]["queries"]:
        pending = dynacert.call("gate_audit", dict(puzzle, claims="".join(claims)))
        assert pending["verdict"] == "inconclusive"
        assert pending["search"]["next"] == gate
        claims[gate] = puzzle["claims"][gate]
    assert dynacert.call("gate_audit", dict(puzzle, claims="".join(claims))) == report
    replay = dict(puzzle, certificate=report["certificate"])
    report.pop("search")
    assert dynacert.call("gate_audit", replay) == report
    assert json.loads(dynacert.call("gate_audit", json.dumps(replay))) == report
    for bad in ["?10", "111", "1100", "11!"]:
        with pytest.raises(ValueError):
            dynacert.call("gate_audit", dict(replay, claims=bad))


def test_audit_matching_output_is_inconclusive():
    result = dynacert.call("gate_audit", {
        "gates": [{"parents": [], "table": "1"}, {"parents": [0], "table": "01"}],
        "claims": "01",
    })
    assert result["verdict"] == "inconclusive"
    assert result["search"]["status"] == "output_matches"
    assert result["search"]["queries"] == [1]
    assert "certificate" not in result
