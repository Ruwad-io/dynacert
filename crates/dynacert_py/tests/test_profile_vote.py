"""PyO3 transport tests for the finite votes and samples checked by Rust."""

import json

import dynacert
import pytest


@pytest.mark.parametrize("data,verdict,cert", [
    ({"hits": ["++-", "+-+", "-++"], "sample_size": 1, "inverse_margin": 10},
     "proved", {"vote": [0, 1, 2]}),
    ({"hits": ["++-", "+-+", "-++"], "sample_size": 1, "inverse_margin": 4},
     "not concluded", {"sample": [0]}),
    ({"hits": ["++--", "+-+-", "+--+"], "sample_size": 1, "inverse_margin": 10},
     "false", {"sample": [1]}),
])
def test_vote_reports(data, verdict, cert):
    result = dynacert.call("profile_vote", data)
    assert result["verdict"] == verdict
    assert result["certificate"] == cert
    assert json.loads(dynacert.call("profile_vote", json.dumps(data))) == result
    replay = dict(data, certificate=cert)
    assert dynacert.call("profile_vote", replay) == result
    assert json.loads(dynacert.call("profile_vote", json.dumps(replay))) == result


def test_vote_abstention_and_bad_proofs():
    data = {"hits": ["++-", "+-+", "-++"], "sample_size": 1, "inverse_margin": 4}
    assert dynacert.call("profile_vote", data)["row_hits"] == [1, 1, 0]
    assert dynacert.call("profile_vote", dict(data, certificate={"vote": [2, 1, 0]}))["verdict"] == "proved"
    for cert in [{"vote": [0, 1]}, {"sample": [3]}, {"vote": [], "sample": [0]}]:
        with pytest.raises(ValueError):
            dynacert.call("profile_vote", dict(data, certificate=cert))
