"""Check both ways to replay sparse Laurent certificates."""
import json

import dynacert
import pytest


def test_laurent_contacts():
    data = dict(omega=[[1]], speed=[[[0], 2, 0], [[1], "1/2", 0], [[-1], "1/2", 0]])
    for observable, status in [
        ([[[1], 0, "1/2"], [[-1], 0, "-1/2"]], "limit_only"),
        ([[[1], 0, -1], [[-1], 0, 1], [[2], 0, "-1/4"], [[-2], 0, "1/4"]], "contact"),
    ]:
        d = dict(data, observable=observable)
        result = dynacert.call("torus_contact", d)
        assert result["status"] == status
        raw = json.dumps(dict(d, witness=result["witness"]))
        assert result == json.loads(dynacert.call("torus_contact", raw))
    with pytest.raises(ValueError):
        dynacert.call("torus_contact", dict(d, witness=[]))
    resonant = dict(omega=[[1], [1]], speed=[[[0, 0], 1, 0]],
                    observable=[[[1, -1], 1, 0], [[-1, 1], 1, 0]])
    assert dynacert.call("torus_contact", resonant)["status"] == "no_constant_residual"
