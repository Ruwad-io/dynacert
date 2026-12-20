"""Cross the PyO3 boundary for positive and inconclusive cubic counts."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_homogeneous_fold():
    d = dict(P=["9/8000", "-3/2", "-7/8000", "-1/2"],
             Q=["3/2", "9/8000", "1/2", "-7/8000"],
             delta="1/1000", coefficient_radius="1/2000000")
    result = dynacert.call("homogeneous_fold", d)
    assert result["two_simple_at"] == "-1/1000000"
    assert result["global_maximum"] == 2
    assert result == json.loads(dynacert.call("homogeneous_fold", json.dumps(d)))
    with pytest.raises(ValueError):
        dynacert.call("homogeneous_fold", dict(d, quadratic=[1]))


def test_signed_ring_and_chart():
    d = dict(vars=["x", "y"], P="-y+x*(1-x^2-y^2)", Q="x", linear="x",
             weight=2, sign=-1, circles=[dict(center=[0, 0], extent=2, radius_squared=1, angular=1)])
    assert dynacert.call("darboux_rings", d)["global_count"] == 1
    assert not dynacert.call("darboux_rings", dict(d, sign=1))["proved"]
    target = dict(m=1, P=[[[0, 1], [-1, 0]]], Q=[[[1, 0], [1, 0]]],
                  box=[[-1, 1]], coefficient_radius="1/10")
    args = dict(target=target, matrix=[[1, 0], [0, 1]], origin=[0, 0],
                time=1, source="pushforward", source_radius="1/100", root_radius="1/50")
    r = dynacert.call("cubic_chart", args)
    assert r["root"] and r["proved"] and len(r["shift_bounds"]) == 18
    assert r == dynacert.call("cubic_chart", dict(args, source=r["source"]))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external cubic families")
def test_cubic_transfer_replays():
    path = Path(os.environ["DYNACERT_DATA"]) / "h3-transfert"
    for cmd, names in [
        ("cubic_chart", ["vingt", "oblique", "debordement"]),
        ("darboux_rings", ["deux", "poids-nul"]),
        ("homogeneous_fold", ["emboites", "moments-refus"]),
    ]:
        for name in names:
            raw = (path / (name + ".json")).read_text()
            expected = (path / "rust" / (name + ".json")).read_text()
            assert json.loads(dynacert.call(cmd, raw)) == json.loads(expected)
    # Archived reports use the previous, weaker sufficient condition.
    for name in ["six-termes", "vingt-emboites", "quadratique-refus"]:
        old = json.loads((path / "rust" / (name + ".json")).read_text())
        result = json.loads(dynacert.call("cubic_two", (path / (name + ".json")).read_text()))
        assert old["proved"] == (name != "quadratique-refus")
        assert result["proved"] and result["global_maximum"] == 2
        if old["proved"]:
            assert result["two_simple_at"] == old["two_simple_at"]
    path = path.parent / "h3-rayons-g"
    for name in ["uniforme", "anisotrope", "quadratique", "hors-rayon"]:
        raw = (path / (name + ".json")).read_text()
        result = json.loads(dynacert.call("cubic_two", raw))
        old = json.loads((path / "rust" / (name + ".json")).read_text())
        assert old["proved"] == (name != "hors-rayon")
        assert result["proved"] and result["global_maximum"] == 2
        if old["proved"]:
            assert result["two_simple_at"] == old["two_simple_at"]
        assert result["normalization"]["projection_factor"] == "3/250000"
    for name in ["q03-vingt", "q03-oblique", "q03-limite"]:
        raw = (path / (name + ".json")).read_text()
        result = json.loads(dynacert.call("cubic_chart", raw))
        assert result["proved"] == (name != "q03-limite")
        assert result == json.loads((path / "rust" / (name + ".json")).read_text())
