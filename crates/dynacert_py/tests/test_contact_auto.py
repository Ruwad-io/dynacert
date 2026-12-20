"""Automatic extraction accepts neither charts nor a proposed contact basis."""
import json

import dynacert
import pytest


def test_auto_and_signed_replay():
    request = dict(vars=["x", "y"], f="x^2*y^2-2*x*y+1",
                   inequalities=[], equalities=[])
    result = dynacert.call("contact_auto", request)
    assert result["outcome"] == "proved" and result["h"] == ["x*y - 1"]
    assert result == json.loads(dynacert.call("contact_auto", json.dumps(request)))
    assert dynacert.call("contact_matrix", result["certificate"]) == result["judge"]
    result["certificate"]["h"] = ["x*y+1"]
    assert dynacert.call("contact_matrix", result["certificate"])["outcome"] == "not_concluded"


def test_auto_refuses_a_missed_branch_and_extra_data():
    request = dict(vars=["x", "y", "z"], f="4*x^6-4*x^3*y^2+y^4+z^2",
                   inequalities=[], equalities=[])
    result = dynacert.call("contact_auto", request)
    assert result["outcome"] == "not_concluded"
    assert result["extraction"]["anchors"] == 1
    assert "certificate" not in result
    with pytest.raises(ValueError):
        dynacert.call("contact_auto", dict(request, charts=[]))


@pytest.mark.parametrize("polynomial,expected", [
    ("4*x^6-4*x^3*y^2+y^4+z^2", ["z", "x^3 - 1/2*y^2"]),
    ("x^4-4*x^2*y^2+4*y^4+z^2", ["z", "x^2 - 2*y^2"]),
    ("9*x^4*y^2+42*x^3*y*z+49*x^2*z^2+9*x^2*y^2+42*x*y*z+49*z^2", ["x*y + 7/3*z"]),
])
def test_dilations_are_replayed_without_search_options(polynomial, expected):
    request = dict(vars=["x", "y", "z"], f=polynomial,
                   inequalities=[], equalities=[], dilations=True)
    result = dynacert.call("contact_auto", request)
    assert result["outcome"] == "proved" and result["h"] == expected
    assert result["subdivisions"] == 0
    assert result == json.loads(dynacert.call("contact_auto", json.dumps(request)))
    assert "dilations" not in result["certificate"]
    assert dynacert.call("contact_matrix", result["certificate"]) == result["judge"]


def test_dilations_do_not_imply_positivity_or_real_solvability():
    request = dict(vars=["x"], f="x^4+4*x^2+4", inequalities=[], equalities=[], dilations=True)
    result = dynacert.call("contact_auto", request)
    assert result["extraction"]["reason"] == "no verified Laurent family"
    with pytest.raises(ValueError):
        dynacert.call("contact_auto", dict(request, dilations=[2]))
    result = dynacert.call("contact_auto", dict(request, vars=["x", "y", "z"],
                                                f="x^4-4*x^2*y^2+4*y^4-z^2"))
    assert result["outcome"] == "not_concluded" and "certificate" not in result
