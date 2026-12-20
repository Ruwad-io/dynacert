"""PyO3 facade only. Mirror the Rust witness and one invalid input."""
import json
import dynacert


def test_ordered_passage():
    edges = [{"signal": 1, "rise_min": "1/4", "fall_max": "1/2"},
             {"signal": 0, "rise_min": "1/2", "fall_max": 0},
             {"signal": 1, "rise_min": "1/2", "fall_max": 0}]
    case = {"edges": edges, "signals": [1, 0, 1]}
    expected = {"tail_lower_bounds": ["5/16", "1/8", "1/16"]}
    assert "ordered_passage" in dynacert.commands()
    assert dynacert.call("ordered_passage", case) == expected
    assert json.loads(dynacert.call("ordered_passage", json.dumps(case))) == expected
    case["edges"] = edges[::2]
    for value in (case, json.dumps(case)):
        try:
            dynacert.call("ordered_passage", value)
        except ValueError as exc:
            assert "adjacent edges" in str(exc)
        else:
            raise AssertionError("an invalid pair of offers was accepted")


if __name__ == "__main__":
    test_ordered_passage()
