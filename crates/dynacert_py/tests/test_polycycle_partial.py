"""Check the partial-resonance test, including nonadjacent pairs."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_reciprocal_pair():
    out = dynacert.call("polycycle_partial", {"speeds": [1, 1, 2, 5, 2, 1]})
    assert out["candidate_masks"] == [1, 4, 5]
    assert out["resonant_masks"] == [5]
    assert out["cyclicity"] == 3 and out["subdivisions"] == 0


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external square data")
def test_partial_replays():
    root = Path(os.environ["DYNACERT_DATA"]) / "h3-resonances-partielles"
    for name in "faible paire opposee inverse multiple triple melange total generique invalide".split():
        path = name + ".json"
        data = json.loads((root / path).read_text())
        out = dynacert.call("polycycle_partial", data)
        assert out == json.loads((root / "rust" / path).read_text())
        if out["proved"]:
            assert out["lower"] <= out["upper"] <= 6
        else:
            assert "upper" not in out
