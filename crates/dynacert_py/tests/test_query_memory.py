"""Check both PyO3 formats against the same finite certificate as the Rust CLI."""
import json
from pathlib import Path
import shutil
import subprocess

import dynacert
import pytest


def test_query_memory():
    base = Path(__file__).resolve().parents[2] / "dynacert" / "tests" / "common"
    query = json.loads((base / "query_memory.json").read_text())
    result = dynacert.call("query_memory", query)
    assert result["lower"] == {"measurements": 2, "continuous": 4, "digital": 3}
    check = dict(query, task="check", certificate=result["certificate"])
    assert dynacert.call("query_memory", check) == result
    assert json.loads(dynacert.call("query_memory", json.dumps(check))) == result
    if shutil.which("dynacert-call"):
        cli = subprocess.run(["dynacert-call", "query_memory", "-"],
                             input=json.dumps(check), text=True, capture_output=True, check=True)
        assert json.loads(cli.stdout) == result
    check["certificate"]["continuous"] = [0, 4]
    with pytest.raises(ValueError):
        dynacert.call("query_memory", check)
