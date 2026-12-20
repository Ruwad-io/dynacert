"""Cubic perturbations of the square, with moving saddles."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_polycycle_split():
    d = dict(box=[[v, v] for v in ("1/2", "3/2", "3/2", "3/2", "1/2", "1/2")],
             coefficient_radius="1/1000000", width="1/16", inward=["1/1000", "11/10000"])
    result = dynacert.call("polycycle_split", d)
    assert result["base_cyclicity"] == 1
    assert result["global_count"] == 1
    assert result["if_present"] == "attracting"
    assert result == json.loads(dynacert.call("polycycle_split", json.dumps(d)))
    d["inward"] = ["-11/10000", "-1/1000"]
    assert dynacert.call("polycycle_split", d)["global_count"] == 0
    with pytest.raises(ValueError):
        dynacert.call("polycycle_split", dict(d, coefficient_radius=-1))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external cubic perturbations")
def test_split_replays():
    path = Path(os.environ["DYNACERT_DATA"]) / "h3-ruptures-g"
    for name in ("ouvertes", "rupture", "inverse", "dehors", "refus", "local"):
        raw = (path / (name + ".json")).read_text()
        expected = (path / "rust" / (name + ".json")).read_text()
        assert json.loads(dynacert.call("polycycle_split", raw)) == json.loads(expected)
@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external square data")
def test_cone_replays():
    path = Path(os.environ["DYNACERT_DATA"]) / "h3-ruptures-g"
    for name, sign in [("cone", 1), ("cone-inverse", -1), ("cone-refus", None)]:
        r = json.loads(dynacert.call("polycycle_cone", (path / (name + ".json")).read_text()))
        assert r == json.loads((path / "rust" / (name + ".json")).read_text())
        assert r["proved"] == (sign is not None)
        assert r.get("one_simple_when_lambda_sign") == sign
