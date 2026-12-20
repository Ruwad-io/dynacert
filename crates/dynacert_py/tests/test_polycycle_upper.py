"""Separate full cubic cyclicity from restricted upper bounds."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_symmetric_identity():
    out = dynacert.call("polycycle_upper", {"speeds": [1] * 6})
    assert out["lower_proved"] and out["lower"] == 6
    assert not out["proved"] and "upper" not in out
    assert out["subdivisions"] == 0


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external square data")
def test_all_bounds():
    root = Path(os.environ["DYNACERT_DATA"]) / "h3-quatre-libres"
    for name in "six miroir signe cinq identite symetrique deux generique propre invalide".split():
        path = name + ".json"
        data = json.loads((root / path).read_text())
        out = dynacert.call("polycycle_upper", data)
        assert out == json.loads((root / "rust" / path).read_text())
        if out["proved"]:
            assert out["lower"] <= out["upper"] <= (15 if out["ratio_product"] == "1" else 12)
        else:
            assert "upper" not in out
