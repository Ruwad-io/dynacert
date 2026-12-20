"""Signed return, exact focal residual and matching of the outer graph."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_return_wall_and_focal_slice():
    for name in ("return_wall", "return_count", "focal_submersion"):
        assert name in dynacert.commands()
    d = dict(
        m=1, box=[["-1/1000000", "1/1000000"]], coefficient_radius="1/1000000000",
        P=[[[0, 1], [-1, 0]], [[1, 0], [0, 1]], [[3, 0], ["1/10", 0]], [[1, 2], ["1/10", 0]]],
        Q=[[[1, 0], [1, 0]], [[0, 1], [0, 1]], [[2, 1], ["1/10", 0]], [[0, 3], ["1/10", 0]]],
        segments=[["-1/500", "1/1000"]], order=3,
    )
    wall = dynacert.call("return_wall", d)
    assert wall["proved"] and wall["cycle_bound"] == 1
    assert wall["paired_margin"] > 0 and wall["normal_lower"] > 0
    with pytest.raises(ValueError):
        dynacert.call("return_wall", dict(d, order=4))

    f = dict(d, P=d["P"][:2], Q=d["Q"][:2], slice=[["P", 3, 0, 0, "1/10000000000"]])
    r = dynacert.call("focal_submersion", f)
    assert r["proved"] and r["rank"] == 1
    assert r == json.loads(dynacert.call("focal_submersion", json.dumps(f)))
    with pytest.raises(ValueError):
        dynacert.call("focal_submersion", dict(f, slice=f["slice"] * 2))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external q03 witnesses")
def test_q03_unfolding_and_join():
    root = Path(os.environ["DYNACERT_DATA"]) / "q03-central"
    d = json.loads((root / "compte.json").read_text())
    r = dynacert.call("focal_submersion", d)
    assert r["proved"] and r["rank"] == 5
    assert r == json.loads(dynacert.call("focal_submersion", (root / "foyer.json").read_text()))
    if os.environ.get("DYNACERT_LONG") == "1":
        count = dynacert.call("return_count", d)
        assert count["proved"] and count["cycle_bound"] == 6 and count["sharp"]
        assert count["focal"] == r and count["outer"]["stability"] == "repelling"
        assert count["positive_cutoff"] == "9/20" and count["joint"] == "13/50"
    d["outer"]["segments"][0][0] = "261/1000"
    with pytest.raises(ValueError):
        dynacert.call("return_count", d)
