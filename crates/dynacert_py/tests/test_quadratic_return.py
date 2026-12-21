"""A common physical clock for the forced ODE and its spatial extension."""
import json
import dynacert
import pytest


def test_quadratic_return():
    d = dict(model="neumann", offset=[16, 20], min_diffusion=12,
             forcing_bound="1/2", frequency_interval=[[0, 1], [1, 4]], task="search")
    r = dynacert.call("quadratic_return", d)
    assert r == json.loads(dynacert.call("quadratic_return", json.dumps(d)))
    assert r["attaining_positive_frequency"] == "1/4"
    assert r["entropy_terms_per_time"][0] == {"log_argument": "4/3", "weight": "3/8"}
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("quadratic_return", d) == r
    d["certificate"]["binary"]["covers"] = []
    with pytest.raises(ValueError):
        dynacert.call("quadratic_return", d)


def test_product_cube():
    d = dict(model="neumann", dimension=1024, min_diffusion=32, offset=[16, 20],
             forcing_bound="1/2", frequency_interval=[[0, 1], [1, 1]], task="search")
    r = dynacert.call("quadratic_return", d)
    assert r["attaining_positive_frequency"] == "1/2"
    assert r["entropy_terms_per_time"] == [{"weight": "1/4", "log_argument": "2"}] * 2
    d.update(task="verify", certificate=r["certificate"], dimension=1023)
    with pytest.raises(ValueError):
        dynacert.call("quadratic_return", d)
