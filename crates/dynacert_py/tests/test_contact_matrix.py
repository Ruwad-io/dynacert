"""Both Python entry formats must check the same exact certificate."""
import json

import dynacert
import pytest


def test_contact_matrix():
    d = dict(
        vars=["x", "y"], inequalities=["x"], equalities=[],
        f="x^2+y^2+x*(x+y)^2", h=["x", "y"], multiplier=1,
        matrix=[["1+x", "x"], ["x", "1+x"]], identity_cofactors=[],
        multiplier_proof=dict(margin=1, squares=[], cofactors=[]),
        matrix_proof=dict(margin=1, squares=[[1, 1, [1, 1]]], cofactors=[]),
    )
    for f, outcome in [(d["f"], "proved"), ("x^2+y^2", "not_concluded")]:
        data = dict(d, f=f)
        result = dynacert.call("contact_matrix", data)
        assert result["outcome"] == outcome
        assert result["parts"]["identity"]["ok"] == (outcome == "proved")
        assert result["parts"]["matrix"]["ok"]
        assert result == json.loads(dynacert.call("contact_matrix", json.dumps(data)))
    with pytest.raises(ValueError):
        dynacert.call("contact_matrix", dict(d, matrix=[[1, 0], ["x", 1]]))
