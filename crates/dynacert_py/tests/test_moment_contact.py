import dynacert
import pytest


def test_strict_separation():
    x = {"vectors": [[1, 1], [2, -1]]}
    out = dynacert.call("moment_contact", x)
    assert out == {
        "verdict": "proved",
        "outcome": "separated",
        "defect": "3/2",
        "moments": ["3/2", "0"],
        "certificate": {"law": ["1/2", "1/2"], "weights": ["1", "1/2"]},
    }
    assert dynacert.call("moment_contact", {**x, "certificate": out["certificate"]}) == out
    out["certificate"]["weights"][1] = "1/3"
    with pytest.raises(ValueError):
        dynacert.call("moment_contact", {**x, "certificate": out["certificate"]})


def test_contact_and_exact_replay():
    x = {"vectors": [[1, 0], [0, 2], [-3, -4]]}
    out = dynacert.call("moment_contact", x)
    assert out["outcome"] == "contact" and out["defect"] == "0"
    assert out["certificate"]["law"] == ["1/2", "1/3", "1/6"]
    assert dynacert.call("moment_contact", {**x, "certificate": out["certificate"]}) == out
    out["certificate"]["law"] = ["1/3", "1/2", "1/6"]
    with pytest.raises(ValueError):
        dynacert.call("moment_contact", {**x, "certificate": out["certificate"]})


def test_signed_products():
    x = {"signs": ["++", "+-"], "left": [[1], [1]], "right": [[1], [1]]}
    out = dynacert.call("moment_contact", x)
    assert out["outcome"] == "contact"
    assert out["certificate"]["law"][3] == "1/2"
    assert dynacert.call("moment_contact", {**x, "certificate": out["certificate"]}) == out
    x.update(left=[[1, 0], [0, 1]], right=[[1, 0], [0, 1]])
    out = dynacert.call("moment_contact", x)
    assert out["defect"] == "1"
    with pytest.raises(ValueError):
        dynacert.call("moment_contact", {**x, "right": [[1]]})


def test_a_positive_gap_below_double_resolution():
    eps = "1/1" + 500 * "0"
    x = {"vectors": [[-1, eps], [1, eps]]}
    out = dynacert.call("moment_contact", x)
    assert out["defect"] == eps
    with pytest.raises(ValueError):
        dynacert.call("moment_contact", {**x, "certificate": {"law": ["1/2", "1/2"], "weights": [0, 0]}})
