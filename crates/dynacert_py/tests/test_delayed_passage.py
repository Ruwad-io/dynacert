"""PyO3 facade only, with the same positive and negative witnesses as Rust."""
import json
import dynacert


def test_delayed_passage():
    case = {"width": 3, "blocks": 2, "wait": "1/4", "isolated": "1/8",
            "next_nonempty": "1/2", "accept": [1]}
    expected = {"offers": [0, 1, 2, 3],
                "lower_bounds": [["1"] * 4, ["1/64", "9/64", "17/64", "25/64"]]}
    assert "delayed_passage" in dynacert.commands()
    assert dynacert.call("delayed_passage", case) == expected
    assert json.loads(dynacert.call("delayed_passage", json.dumps(case))) == expected
    case["isolated"] = "1/3"
    for value in (case, json.dumps(case)):
        try:
            dynacert.call("delayed_passage", value)
        except ValueError as exc:
            assert "exceeds one" in str(exc)
        else:
            raise AssertionError("an invalid sum of probabilities was accepted")


if __name__ == "__main__":
    test_delayed_passage()
