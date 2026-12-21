"""PyO3 facade tests only. All algebra and witness checks run in Rust."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_repeated_roots_and_matrix_replay():
    args = dict(vars=["x"], f="x^4-10*x^3+37*x^2-60*x+36",
                inequalities=[], equalities=[], completion=True)
    v = dynacert.call("contact_auto", args)
    assert v["h"] == ["x^2 - 5*x + 6"]
    assert v["judge_command"] == "contact_matrix"
    assert dynacert.call("contact_matrix", v["certificate"]) == v["judge"]
    assert v == json.loads(dynacert.call("contact_auto", json.dumps(args)))


def test_two_kinds_of_nonmatrix_witness():
    args = dict(vars=["x", "y"], f="x^4*y^2+x^2*y^4-3*x^2*y^2+1",
                inequalities=[], equalities=[], completion=True)
    v = dynacert.call("contact_auto", args)
    assert v["outcome"] == "proved" and v["judge"]["parts"]["tight"]
    assert dynacert.call("contact_auto", v["certificate"]) == v["judge"]
    v["certificate"]["completion_proof"]["circuit_weights"] = ["1/2", "1/4", "1/4"]
    assert dynacert.call("contact_auto", v["certificate"])["outcome"] == "not_concluded"
    args["f"] = "(x-y^2)^2+(y-3)^2-1/100"
    v = dynacert.call("contact_auto", args)
    assert v["outcome"] == "refuted"
    assert dynacert.call("contact_auto", v["counterexample"])["judge"] == v["judge"]
    v["counterexample"]["inequalities"] = ["-y"]
    assert dynacert.call("contact_auto", v["counterexample"])["outcome"] == "not_concluded"
    with pytest.raises(ValueError):
        dynacert.call("contact_auto", dict(args, dilations=True))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external contact examples")
def test_archived_replays():
    root = Path(os.environ["DYNACERT_DATA"]) / "g-contact-profils"
    for path in sorted(root.glob("*.json")):
        result = dynacert.call("contact_auto", json.loads(path.read_text()))
        assert result == json.loads((root / "rust" / path.name).read_text())
        if result["outcome"] == "proved":
            assert dynacert.call(result["judge_command"], result["certificate"]) == result["judge"]
        elif result["outcome"] == "refuted":
            assert dynacert.call("contact_auto", result["counterexample"])["judge"] == result["judge"]
        else:
            assert path.stem == "refus"
