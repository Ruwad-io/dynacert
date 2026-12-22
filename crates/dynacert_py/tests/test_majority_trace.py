import json

import dynacert
import pytest


@pytest.mark.parametrize(
    "rows, target, verdict, distance, radius",
    [
        (["-"], "+", "false", 1, None),
        (["--", "++"], "+-", "false", 1, None),
        (["-+", "+-"], "+-", "proved", 0, None),
        (["+--", "-+-", "--+"], "---", "proved", 1, 0),
        (["+--+--", "-+--+-", "--+--+"], "------", "proved", 2, 1),
    ],
)
def test_majority_trace(rows, target, verdict, distance, radius):
    payload = {"rows": rows, "target": target}
    result = dynacert.call("majority_trace", payload)
    assert (result["verdict"], result["distance"], result["robust_through"]) == (
        verdict, distance, radius
    )
    for data in [payload, dict(payload, certificate=result["certificate"])]:
        assert dynacert.call("majority_trace", data) == result
        assert json.loads(dynacert.call("majority_trace", json.dumps(data))) == result
    with pytest.raises(ValueError):
        dynacert.call("majority_trace", dict(payload, certificate={"nearest": len(rows)}))
