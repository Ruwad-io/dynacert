"""An exact zero event frequency cannot be replaced by a small number."""
import dynacert
import pytest


def test_sofic_frequency():
    d = dict(task="search", vertices=1, relation_vertices=2, event=[2], frequency=[0, 1],
             source=[[0, 0, 0], [0, 0, 1], [0, 0, 2]],
             relation=[[0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 2, 2],
                       [1, 1, 0, 0], [1, 1, 0, 1], [1, 1, 1, 0], [1, 1, 1, 1]])
    out = dynacert.call("sofic_frequency", d)
    assert out["entropy_terms"] == [{"weight": "1", "log_argument": "1"}]
    d.update(task="verify", certificate=out["certificate"])
    assert dynacert.call("sofic_frequency", d) == out
    d["frequency"] = [1, 1000000]
    with pytest.raises(ValueError):
        dynacert.call("sofic_frequency", d)
