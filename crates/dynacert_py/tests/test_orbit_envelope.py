"""Python calls the same Rust search and replay for every readout."""
import json

import dynacert
import pytest


def invoke(d):
    r = dynacert.call("orbit_envelope", d)
    assert r == json.loads(dynacert.call("orbit_envelope", json.dumps(d)))
    return r


def test_new_objectives_share_one_table():
    d = dict(prior=["1/6", "1/3", "1/2"], tolerance=0, letters=[
        [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]]])
    r = invoke(d)
    assert r["gap"] == "0" and not r["answers"]
    d["readouts"] = [[-1, 2, 1], [3, 3, 3]]
    assert invoke(d)["certificate"] == r["certificate"]
    d["certificate"] = r["certificate"]
    q = invoke(d)
    assert "search" not in q and q["verdict"] == "exact"
    assert [a["lower"] for a in q["answers"]] == ["7/6", "3"]
    d["certificate"]["words"][0] = [3]
    with pytest.raises(ValueError):
        invoke(d)


def test_asymptotic_value_and_contact():
    d = dict(prior=[1, 0, 0], tolerance="1/1000", letters=[
        [["1/2", "1/2", 0], [0, 1, 0], [0, 0, 1]]], readouts=[[0, 1, 0]])
    r = invoke(d)
    assert r["verdict"] == "within_tolerance"
    assert r["answers"][0]["upper"] == "1"
    assert r["answers"][0]["lower"] != "1"
    d["certificate"] = r["certificate"]
    r.pop("search")
    assert invoke(d) == r
    d["tolerance"] = 0
    assert invoke(d)["verdict"] == "bounded"
    d["certificate"]["heights"][1] = "999999999999999999/1000000000000000000"
    with pytest.raises(ValueError):
        invoke(d)


def test_midpoint_defect_and_inexact_input():
    row = ["1/2", 0, "1/2"]
    d = dict(prior=[0, 1, 0], letters=[[row, row, row]], tolerance="1/3",
             certificate=dict(words=[[], [0]], grid=[0, 1],
                              heights=["1/2", 1, "1/2", 1, 1, 1]))
    q = invoke(d)
    assert q["gap"] == "1/4" and q["gap_witness"]["middle"] == "1/2"
    with pytest.raises(ValueError):
        invoke(dict(d, tolerance=0.1))
