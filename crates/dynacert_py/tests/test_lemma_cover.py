"""Front end only. Rust checks the identical mask data through JSON, PyO3 and the CLI."""
import json
from pathlib import Path
import shutil
import subprocess

import dynacert
import pytest


def request():
    base = Path(__file__).resolve().parents[2] / "dynacert" / "tests" / "common"
    return json.loads((base / "lemma_cover.json").read_text())


def call(d):
    r = dynacert.call("lemma_cover", d)
    assert r == json.loads(dynacert.call("lemma_cover", json.dumps(d)))
    return r


def test_replay_and_refusal():
    d = request()
    assert "lemma_cover" in dynacert.commands()
    plan = call(dict(d, task="plan"))
    assert plan["verdict"] == "planned"
    check = dict(d, task="check", certificate=plan["certificate"])
    r = call(check)
    assert r == call(d)
    assert r["verdict"] == "optimal"
    assert r["price"] == {"lower": 3, "upper": 3}
    assert r["packing_lower"] == 2
    assert r["count"] == {"words": "0", "subsets": 64, "price_lower": 3}
    with pytest.raises(ValueError):
        call(dict(check, certificate={"selected": [0, 1], "packing": []}))
    with pytest.raises(ValueError):
        call(dict(d, costs=[1, 1, True, 1]))
    with pytest.raises(ValueError):
        call(dict(check, certificate={"missing": 3}))


def test_paid_reuse_and_gap():
    r = call({"target": "11", "library": ["10", "01", "11"], "costs": [0, 1, 2]})
    assert r["price"] == {"lower": 1, "upper": 1}
    missing = call({"target": "101", "library": ["011"]})
    assert missing["verdict"] == "uncovered"
    assert missing["missing"] == 0


@pytest.mark.skipif(shutil.which("dynacert-call") is None, reason="optional CLI not installed")
def test_cli_and_python_agree_on_same_witness():
    d = request()
    inp = dict(d, task="check", certificate=call(d)["certificate"])
    raw = subprocess.run(
        ["dynacert-call", "lemma_cover", "-"], input=json.dumps(inp),
        text=True, capture_output=True, check=True,
    )
    assert json.loads(raw.stdout) == call(inp)
