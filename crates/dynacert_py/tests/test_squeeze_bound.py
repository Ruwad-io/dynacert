"""Facade only. Replay a Rust certificate through both PyO3 formats."""
import json

import dynacert
import pytest


def test_squeeze_bound():
    data = {"task": "search", "map": [[100, []]], "cost": [0, [[0, 1]]],
            "noise": "1/4", "resolution": "1/8"}
    result = dynacert.call("squeeze_bound", data)
    assert result["lower"] == "3/4"
    data.update(task="verify", certificate=result["certificate"])
    assert json.loads(dynacert.call("squeeze_bound", json.dumps(data))) == result
    data["certificate"]["cycle"] = []
    with pytest.raises(ValueError, match="cycle"):
        dynacert.call("squeeze_bound", data)
