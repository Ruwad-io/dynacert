"""PyO3 facade. Exercise the same witness as the Rust test, with both encodings."""
import json
import dynacert


def test_birth_death():
    case = {"forward": ["1/2", "1/2"], "backward": ["1/4", "1/4"]}
    expected = {"mean_from_left": "5", "mean_from_right": "16",
                "mass_left": "1/7", "mass_right": "4/7", "monotone": True}
    assert "birth_death" in dynacert.commands()
    assert dynacert.call("birth_death", case) == expected
    assert json.loads(dynacert.call("birth_death", json.dumps(case))) == expected
    bad = {"forward": [1, "3/4"], "backward": ["1/2", "1/8"]}
    for value in (bad, json.dumps(bad)):
        try:
            dynacert.call("birth_death", value)
        except ValueError as exc:
            assert "row 1" in str(exc)
        else:
            raise AssertionError("invalid row accepted")


if __name__ == "__main__":
    test_birth_death()
