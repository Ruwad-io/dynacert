"""PyO3 facade checks for the cut certificates from the Rust profile_cuts tests."""

import json

import dynacert
import pytest


@pytest.mark.parametrize(
    "first,second,cuts,bound",
    [
        ([0, 0, 0, 1, 1, 1, 1, 1, 1], [0, 0, 0, 0, 0, 0, 1, 1, 1], [], 0),
        ([0, 0, 0, 1, 1, 1, 1, 1, 1, 1], [0, 0, 0, 0, 0, 0, 1, 1, 1, 1], [8], 1),
    ],
)
def test_profile_cuts(first, second, cuts, bound):
    data = {
        "profiles": [{"labels": first, "errors": 1}, {"labels": second, "errors": 1}],
        "min_pairs": 1,
    }
    out = dynacert.call("profile_cuts", data)
    assert out["cuts"] == cuts
    assert out["lower_bound"] == bound
    assert out["verdict"] == ("proved" if cuts else "false")
    assert out == json.loads(dynacert.call("profile_cuts", json.dumps(data)))
    replay = dict(data, certificate=out["certificate"])
    assert dynacert.call("profile_cuts", replay) == out
    assert json.loads(dynacert.call("profile_cuts", json.dumps(replay))) == out
    replay["certificate"]["partners"][0][:3] = [0, 1, 2]
    with pytest.raises(ValueError):
        dynacert.call("profile_cuts", replay)


def test_profile_cuts_mixed_and_singleton():
    data = {
        "profiles": [
            {"labels": [8, 8, 8, 8, 8, 8, 8, 8], "errors": 1},
            {"labels": [0, 1, 0, 1, 0, 1, 0, 1], "errors": 0},
        ],
        "min_pairs": 2,
    }
    result = dynacert.call("profile_cuts", data)
    assert result["guaranteed"] == [0, 1, 2, 3, 2, 1, 0]
    assert result["cuts"] == [3, 4, 5]
    single = {"profiles": [{"labels": [8], "errors": 0}], "min_pairs": 1}
    out = dynacert.call("profile_cuts", single)
    assert out["guaranteed"] == []
    assert out["verdict"] == "false"
    with pytest.raises(ValueError):
        dynacert.call("profile_cuts", dict(data, min_pairs=0))
