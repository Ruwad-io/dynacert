"""Separate qualitative finiteness, cone estimates and conditional bounds."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_no_numeric_bound_without_index():
    v = dynacert.call("polycycle_identity", {"speeds": [2, 2, 3, 5, 7, 5]})
    assert v["finite_cyclicity"] and "upper" not in v and "cone_upper" not in v
    with pytest.raises(ValueError):
        dynacert.call("polycycle_identity", {"speeds": [1] * 6, "width": 1})


def test_double_root():
    v = dynacert.call("dulac_rolle", dict(order=2, decay=1, rate_bound=0, left="1/4", right=0))
    assert not v["proved"] and v["gap"] == "0"


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external coefficients")
def test_return_archives():
    root = Path(os.environ["DYNACERT_DATA"]) / "h3-identite-complete"
    for method, names in [
        ("polycycle_identity", "separable integrable transverse tangent partiel derive"),
        ("dulac_rolle", "limite double extremites collision"),
    ]:
        for name in names.split():
            path = name + ".json"
            out = dynacert.call(method, json.loads((root / path).read_text()))
            assert out == json.loads((root / "rust" / path).read_text())
            if method == "polycycle_identity":
                assert "upper" not in out
                assert ("cone_upper" in out) == (name == "transverse")
