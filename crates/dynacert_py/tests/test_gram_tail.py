"""Exercise the two interfaces of the Rust Gaussian record bound."""
import json
import dynacert
import pytest


@pytest.mark.parametrize("d, verdict", [(1, "insufficient"), (2, "insufficient"),
                                         (3, "sufficient"), (4, "sufficient")])
def test_gram_tail(d, verdict):
    v = dict(task="search", contract="attained", twice_power=d, prefix=2**21,
             scale_squared=1, tolerance="1/100")
    r = dynacert.call("gram_tail", v)
    assert r == json.loads(dynacert.call("gram_tail", json.dumps(v)))
    assert r["verdict"] == verdict
    v.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("gram_tail", v) == r
    v["certificate"]["upper"] = "0"
    with pytest.raises(ValueError):
        dynacert.call("gram_tail", v)
