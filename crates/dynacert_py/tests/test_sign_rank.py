import dynacert
import pytest


def test_sign_rank_table_and_replay():
    table = {"rows": ["++", "+-"]}
    out = dynacert.call("sign_rank", table)
    assert out == {
        "verdict": "proved",
        "sign_rank_lower": "2",
        "fourth_moment": "8",
        "rank_one": False,
        "dimensions": ["2", "2"],
        "certificate": {"negative_rectangles": "4", "lower": "2"},
    }
    table["certificate"] = out["certificate"]
    assert dynacert.call("sign_rank", table) == out
    table["certificate"]["negative_rectangles"] = "2"
    with pytest.raises(ValueError):
        dynacert.call("sign_rank", table)


def test_sign_rank_stream():
    data = {
        "order": "xy" * 64,
        "automaton": {
            "initial": 0,
            "next": [[2, 3], [4, 5], [0, 0], [0, 1], [1, 1], [1, 0]],
            "labels": [0, 1, 0, 0, 0, 0],
        },
    }
    out = dynacert.call("sign_rank", data)
    assert out["fourth_moment"] == str(2**192)
    assert out["sign_rank_lower"] == str(2**32)
    assert dynacert.call("sign_rank", {**data, "certificate": out["certificate"]}) == out
    one = dynacert.call("sign_rank", {"rows": ["-+-", "+-+", "+-+"]})
    assert one["rank_one"] and one["sign_rank_lower"] == "1"
    with pytest.raises(ValueError):
        dynacert.call("sign_rank", {**data, "order": "10"})
