"""Recheck the rational frame including both parameter shifts."""
import os
import json
from pathlib import Path

import dynacert
import pytest


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external cubic families")
def test_adjusted_frames():
    root = Path(os.environ["DYNACERT_DATA"]) / "h3-rayons-adaptes"
    for name in "central oblique complet mixte bord echec etendu-central etendu-oblique".split():
        path = name + ".json"
        data = json.loads((root / path).read_text())
        result = json.loads((root / "rust" / path).read_text())
        assert dynacert.call("cubic_frame", data)["proved"] == result["proved"]
        data["frame"] = result["frame"]
        result.pop("lp")
        assert dynacert.call("cubic_frame", data) == result
        if "source_box" in data:
            assert len(data["frame"]) == 12
            data["source_box"] = data["target"]["box"]
            assert not dynacert.call("cubic_frame", data)["proved"]
            data["frame"].pop()
            with pytest.raises(ValueError):
                dynacert.call("cubic_frame", data)
