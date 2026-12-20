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
