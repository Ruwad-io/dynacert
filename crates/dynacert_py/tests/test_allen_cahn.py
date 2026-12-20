"""Replay the exact scalar inequalities through both facade formats."""
import json
from fractions import Fraction

import dynacert
import pytest


def test_allen_cahn():
    data = {"task": "search", "constant": "19/16", "cosine": "1/400",
            "force_constant": "1995/4096", "force_cosine": "955/102400",
            "threshold": "1/1000", "step": "1/320", "noise": "3/100000000"}
    out = dynacert.call("allen_cahn", data)
    assert out["outcome"] == "proved"
    assert Fraction(out["certificate"]["lower"]) > Fraction(1, 2000)
    data.update(task="verify", certificate=out["certificate"])
    assert json.loads(dynacert.call("allen_cahn", json.dumps(data))) == out
    data["certificate"]["lower"] = "1"
    with pytest.raises(ValueError, match="incorrect lower"):
        dynacert.call("allen_cahn", data)
