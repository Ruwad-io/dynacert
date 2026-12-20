"""Cyclicity with two or three prescribed connections free."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_block_orientation():
    d = dict(speeds=[1, 2, 2, "8/5", 4, "224/65"], free=["top", "bottom", "right"])
    r = dynacert.call("polycycle_blocks", d)
    assert r["cyclicity"] == 5 and r["reverse_time"]
    assert r == json.loads(dynacert.call("polycycle_blocks", json.dumps(d)))
    assert dynacert.call("polycycle_blocks", dict(d, free=["bottom", "top", "left"]))["cyclicity"] == 4
    with pytest.raises(ValueError):
        dynacert.call("polycycle_blocks", dict(d, free=["right", "right"]))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external square data")
def test_block_replays():
    path = Path(os.environ["DYNACERT_DATA"]) / "h3-ruptures-blocs"
    for name in ("un", "deux", "trois", "trois-hors-resonance", "quatre", "cinq", "identite", "refus"):
        raw = (path / (name + ".json")).read_text()
        expected = (path / "rust" / (name + ".json")).read_text()
        assert json.loads(dynacert.call("polycycle_blocks", raw)) == json.loads(expected)
def test_one_unit_block():
    out = dynacert.call("polycycle_blocks", {"speeds": [1, 1, 3, 5, 2, 1],
                                             "free": ["bottom", "top", "left"]})
    assert out["block_products"] == ["1", "3", "5"] and out["cyclicity"] == 2
