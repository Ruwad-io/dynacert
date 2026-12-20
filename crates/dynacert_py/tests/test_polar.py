"""Exercise the same Rust entry points via dictionaries and JSON text."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_polar_branch_transport():
    d = dict(
        m=1, box=[["-1/500", "1/500"]], ray=["1/20", "1/5"],
        P=[[[0, 1], [-1, 0]], [[1, 0], [0, 1]], [[3, 0], ["-1/10", 0]], [[1, 2], ["-1/10", 0]]],
        Q=[[[1, 0], [1, 0]], [[0, 1], [0, 1]], [[2, 1], ["-1/10", 0]], [[0, 3], ["-1/10", 0]]],
        lambda0="0", alpha="1/4", segments=[["1/10", "101/1000"]],
    )
    for name in ("origin_slope", "return_branch", "polar_barrier", "equilibrium_indices"):
        assert name in dynacert.commands()
    r = dynacert.call("return_branch", d)
    assert r == json.loads(dynacert.call("return_branch", json.dumps(d)))
    assert r["proved"] and r["stability"] == "attracting"
    assert dynacert.call("origin_slope", dict(d, radius="1/10"))["slope_sign"] == 1
    d["coefficient_radius"] = "1/1000000000"
    robust = dynacert.call("return_branch", d)
    assert robust["proved"] and robust["coefficient_radius"] == d["coefficient_radius"]
    graph = dynacert.call("return_branch", dict(d, criterion="graph"))
    assert graph["proved"] and "stability" not in graph
    with pytest.raises(ValueError):
        dynacert.call("return_branch", dict(d, coefficient_radius="-1"))
    b = dict(d, radius="1", seed="1/10", ray=["1/20", "1/4"], half_turn=["1/50", "11/500"])
    assert dynacert.call("polar_barrier", b)["half_turn"]["proved"]


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external q03 witnesses")
def test_q03_small_external_inputs():
    root = Path(os.environ["DYNACERT_DATA"])
    for command, path in [
        ("equilibrium_indices", "q03-suite-raccord/a0.json"),
        ("section", "q03-suite-k4/robuste/fin0.json"),
        ("separatrix_loop", "q03-suite-k4/robuste/s0.json"),
    ]:
        raw = (root / path).read_text()
        report = json.loads(dynacert.call(command, raw))
        assert report["outcome"] == "proved"
        if command == "equilibrium_indices":
            assert report["saddles"] == 4 and report["real"] == 5
        else:
            assert report["cubic_radii"] == json.loads(raw)["problem"]["cubic_radii"]
