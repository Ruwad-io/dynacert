"""Rust profile widths, both PyO3 formats, including exact replay."""
import json

import dynacert
import pytest


def actual(levels):
    data = {"levels": levels}
    result = dynacert.call("profile_width", data)
    assert result == json.loads(dynacert.call("profile_width", json.dumps(data)))
    replay = {**data, "certificate": result["certificate"]}
    assert result == dynacert.call("profile_width", replay)
    assert result == json.loads(dynacert.call("profile_width", json.dumps(replay)))
    return result


def test_exact_width():
    first = {"width": 1, "labels": "01"}
    second = {"width": 1, "labels": "0101", "edges": [[0, 1], [1, 2], [2, 3]]}
    out = actual([first, second, first])
    assert out["verdict"] == "false"
    assert out["cut"] == {"level": 0, "required": "2", "available": "1"}
    assert out["rises"] == [1, 2, 1]
    assert out["bottom"] == "2"
    assert actual([{**first, "width": 2}, second, first])["verdict"] == "proved"
    assert actual([first, {**second, "edges": []}, first])["local"] == 1
    out["certificate"][1]["rank"][1] = 0
    data = {"levels": [first, second, first], "certificate": out["certificate"]}
    with pytest.raises(ValueError):
        dynacert.call("profile_width", data)


def test_large_width():
    levels = [{"width": str(2**i), "labels": "01101001"} for i in reversed(range(111))]
    out = actual(levels)
    assert out["verdict"] == "proved"
    assert out["bottom"] == str(2**110)
    levels[1]["width"] = str(2**109 - 1)
    assert actual(levels)["cut"]["level"] == 1


@pytest.mark.parametrize("bad", [
    {"width": 0, "labels": "10"},
    {"width": 1, "labels": "0x"},
    {"width": 1, "labels": "01", "edges": [[0, 1], [1, 0]]},
    {"width": 1, "labels": "01", "edges": [[0, 2]]},
])
def test_bad_input(bad):
    with pytest.raises(ValueError):
        dynacert.call("profile_width", {"levels": [{"width": 1, "labels": "01"}, bad]})
