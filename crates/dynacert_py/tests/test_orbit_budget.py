# Binding regression only. The product-model arithmetic lives in the Rust core.
import json
import dynacert
import pytest


def test_cycle_budget():
    model = {"dimension": 3, "cells_per_axis": 10, "period": 4,
             "noise": "1/100", "slope": "3/2",
             "modes": [{"radius": 1, "rate": "1/2"}]}
    out = dynacert.call("orbit_budget", model)
    assert out == json.loads(dynacert.call("orbit_budget", json.dumps(model)))
    cert = out["certificate"]
    assert cert["worst_certified_loss"] == "8/25"
    assert cert["minimax_absolute_error"] == "7/200"
    assert dynacert.call("orbit_budget", {**model, "certificate": cert}) == out
    cert["phase_coefficient"] = "0"
    with pytest.raises(ValueError):
        dynacert.call("orbit_budget", {**model, "certificate": cert})
    with pytest.raises(ValueError):
        dynacert.call("orbit_budget", {**model, "period": 1})
