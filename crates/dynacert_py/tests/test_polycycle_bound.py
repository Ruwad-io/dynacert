"""Four saddles on an invariant square, through the public PyO3 API."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_polycycle_resonance_and_passage():
    d = dict(box=[[1, 1], [2, 2], [2, 2], [2, 2], [4, 4], [4, 4]],
             width="1/100000000000000000000")
    result = dynacert.call("polycycle_bound", d)
    assert result["collar_count"] == 0
    assert result["ratio_product"] == ["1", "1"]
    assert result == json.loads(dynacert.call("polycycle_bound", json.dumps(d)))
    d["box"][4] = ["3999999999999/1000000000000", "4000000000001/1000000000000"]
    result = dynacert.call("polycycle_bound", d)
    assert result["exact_on_necessary_side"] and result["necessary_product_sign"] == 1
    assert "collar_count" not in result
    with pytest.raises(ValueError):
        dynacert.call("polycycle_bound", dict(d, width=0))


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external saddle products")
def test_polycycle_replays():
    path = Path(os.environ["DYNACERT_DATA"]) / "h3-polycycles-g"
    for name in ("resonance", "traversee", "centre", "indecis", "mixte", "inverse"):
        raw = (path / (name + ".json")).read_text()
        expected = (path / "rust" / (name + ".json")).read_text()
        assert json.loads(dynacert.call("polycycle_bound", raw)) == json.loads(expected)
def test_local_cyclicity():
    data = {"box": [[1,1], [2,2], [2,2], [1,1], [2,3], [2,2]]}
    r = dynacert.call("polycycle_cyclicity", data)
    assert r["ratio_product"] == ["1", "4/3"]
    assert r["resonance_attained"] and not r["resonant_everywhere"]
    assert r["maximum_cyclicity"] == 1 and "collar_count" not in r
    with pytest.raises(ValueError):
        dynacert.call("polycycle_cyclicity", dict(data, width="1/100"))
