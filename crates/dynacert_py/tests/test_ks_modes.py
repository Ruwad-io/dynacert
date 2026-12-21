"""Replay the same Fourier projection certificate through PyO3."""
import json
import dynacert
import pytest


def test_ks_modes():
    d = dict(task="search", nu="303/2500")
    r = dynacert.call("ks_modes", d)
    assert r == json.loads(dynacert.call("ks_modes", json.dumps(d)))
    assert r["modes"] == 14
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("ks_modes", d) == r
    d["certificate"]["cone"]["gamma"] = "0"
    with pytest.raises(ValueError):
        dynacert.call("ks_modes", d)


def test_ks_modes_interval():
    d = dict(task="search", nu="303/2500", nu_max="7/50")
    r = dynacert.call("ks_modes", d)
    assert r["modes"] == 14
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("ks_modes", d) == r
    d.pop("nu_max")
    with pytest.raises(ValueError):
        dynacert.call("ks_modes", d)


def test_ks_modes_fit():
    d = dict(task="search", nu="303/2500", nu_max="7/50",
             fit=dict(time="1/100", noise=0, residual=0, force_error=0))
    r = dynacert.call("ks_modes", d)
    assert r["certificate"]["fit"]["data_squared"] == "0"
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("ks_modes", d) == r
    d["fit"]["force_error"] = "1/1000"
    with pytest.raises(ValueError):
        dynacert.call("ks_modes", d)
