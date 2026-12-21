"""PyO3 facade tests of the exact causal transcript counts."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("holds, probes, verdict", [(2, 0, "insufficient"),
                                                   (1, 0, "impossible"),
                                                   (1, 1, "sufficient")])
def test_causal_cover(holds, probes, verdict):
    v = dict(task="search", length=4, single_tags=1, double_tags=1, hold_alphabet=4,
             holds=holds, probes=probes, check_bits=2, messages="23")
    r = dynacert.call("causal_cover", v)
    assert r == json.loads(dynacert.call("causal_cover", json.dumps(v)))
    assert r["verdict"] == verdict
    assert r["certificate"]["minimum_probes"] == 1
    v.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("causal_cover", v) == r
    v["certificate"]["minimum_probes"] = 0
    with pytest.raises(ValueError):
        dynacert.call("causal_cover", v)
