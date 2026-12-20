"""Python facade tests only. All mathematical decisions belong to dynacert::api."""
import copy
import json

import dynacert
import pytest


def test_dict_matches_json_and_keeps_input():
    data = {"n_rows": 3, "n_base": 2, "l": [(0, 0, 1.0), (1, 1, 1.0),
            (2, 0, -1.0), (2, 1, -1.0)], "psi": [0.0] * 3, "c": 0.0, "form": "margin"}
    before = copy.deepcopy(data)
    report = dynacert.call(name="lp", input=data)
    raw = dynacert.call(name="lp", input=json.dumps(data))
    assert isinstance(raw, str)
    assert isinstance(report, dict)
    original = json.loads(raw)
    assert report.pop("seconds") >= 0
    assert original.pop("seconds") >= 0
    assert report == original
    assert len(report["dual"]) == 3
    assert data == before


def test_rational_and_boolean_match_json():
    data = {"n_rows": 3, "n_base": 2, "l": [[0, 0, 1.0], [1, 1, 1.0],
            [2, 0, -1.0], [2, 1, -1.0]], "psi": [0.0] * 3, "c": 0.0, "form": "margin",
            "unused": [None, False, True, "1/3", -(2**63), 2**64 - 1]}
    assert dynacert.call("lp", data)["dual"] == json.loads(dynacert.call("lp", json.dumps(data)))["dual"]


@pytest.mark.parametrize("bad", [
    float("nan"), float("inf"), -float("inf"), 2**64, -(2**63)-1,
    {1: "not a string", "1": "key collision"}, object(), {1, 2},
])
def test_bad_value_is_not_silently_converted(bad):
    with pytest.raises(ValueError, match="non-finite|integer outside|keys must|JSON-compatible"):
        dynacert.call("lp", {"nested": [bad]})


def test_cycle_is_refused():
    data = {}
    data["self"] = data
    with pytest.raises(ValueError, match="cyclic"):
        dynacert.call("lp", data)


def test_contract_and_errors():
    with pytest.raises(ValueError, match="dict or JSON"):
        dynacert.call("lp", [])
    with pytest.raises(ValueError, match="unknown command"):
        dynacert.call("absent", {})
    with pytest.raises(ValueError, match="INPUT REFUSED"):
        dynacert.call("verify", {})



def test_exact_certificate_is_unchanged():
    data = {"polys": [{"deg": [1, 1], "monomials": [
            [[1, 0], "1/3"], [[0, 1], "1/7"]]}],
            "cells": [[["1", "2"], ["0", "1"]]], "depth": 0}
    assert dynacert.call("min", data) == {"min": "1/3"}
    assert dynacert.call("min", data) == json.loads(dynacert.call("min", json.dumps(data)))
