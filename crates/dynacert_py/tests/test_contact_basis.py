"""Neither generators nor square directions are supplied by the caller."""
import json

import dynacert
import pytest


def test_chart_basis_and_autonomous_replay():
    data = dict(vars=["x", "y"], inequalities=[], equalities=[],
                f="x^2*y^2", parameters=["t"], charts=[["t", 0]])
    missing = dynacert.call("contact_basis", data)
    assert missing["outcome"] == "not_concluded"
    assert "certificate" not in missing
    data["charts"].append([0, "t"])
    result = dynacert.call("contact_basis", data)
    assert result["outcome"] == "proved" and result["h"] == ["x*y"]
    assert result == json.loads(dynacert.call("contact_basis", json.dumps(data)))
    assert dynacert.call("contact_matrix", result["certificate"]) == result["judge"]
    with pytest.raises(ValueError):
        dynacert.call("contact_basis", dict(data, h=["x*y"]))


def test_coordinate_basis():
    data = dict(vars=["x", "y", "z"], inequalities=[], equalities=[],
                f="2*x^2*y^2+3*x^2*z^2+2*y^2*z^2+2*x^2*y*z-2*x*y*z^2")
    result = dynacert.call("contact_basis", data)
    assert result["outcome"] == "proved"
    assert set(result["h"]) == {"x*y", "y*z", "x*z"}
    assert result["subdivisions"] == 0
