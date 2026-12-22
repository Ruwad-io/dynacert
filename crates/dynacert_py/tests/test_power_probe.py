"""Front end only. CLI and PyO3 replay the same compressed Rust certificate."""
import json
from pathlib import Path
import shutil
import subprocess

import dynacert
import pytest


def request():
    base = Path(__file__).resolve().parents[2] / "dynacert" / "tests" / "common"
    return json.loads((base / "power_probe.json").read_text())


def call(d):
    r = dynacert.call("power_probe", d)
    assert r == json.loads(dynacert.call("power_probe", json.dumps(d)))
    return r


def test_replay_and_refusal():
    d = request()
    r = call(d)
    assert r["verdict"] == "separated"
    check = dict(d, task="check", certificate=r["certificate"])
    assert call(check) == r
    assert call(dict(d, task="plan"))["certificate"] == r["certificate"]
    assert call(dict(check, tail=-1))["verdict"] == "unknown"
    with pytest.raises(ValueError):
        call(dict(d, labels=[True]))


def test_long_generic_product():
    d = {"task": "product", "prior": [1, 0],
         "letters": [[[1, 0], [0, 1]], [[0, 1], [1, 0]]],
         "accepting": [1], "modulus": 2, "start": 0,
         "stages": [[1, "1000000000000000000000000000000000000001"]]}
    assert call(d)["probability"] == {"lower": "1", "upper": "1"}


@pytest.mark.skipif(shutil.which("dynacert-call") is None, reason="optional CLI not installed")
def test_cli_and_python_agree_on_same_witness():
    d = request()
    r = call(d)
    c = dict(d, task="check", certificate=r["certificate"])
    out = subprocess.run(
        ["dynacert-call", "power_probe", "-"], input=json.dumps(c),
        check=True, text=True, capture_output=True
    )
    assert json.loads(out.stdout) == r
