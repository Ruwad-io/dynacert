"""Cross the PyO3 boundary for cubic frames and splitting choices."""
import json
import os
from pathlib import Path

import dynacert
import pytest


def test_resonant_prefixes():
    r = dynacert.call("polycycle_breaks", {"speeds": [1, 2, 2, "8/5", 4, "224/65"]})
    assert r["seven_parameter_one_break_cyclicity"] == 2
    assert r["full_cubic_four_breaks_lower"] == 5
    with pytest.raises(ValueError):
        dynacert.call("polycycle_breaks", {"speeds": [1, 2, 2, 1, 1]})


@pytest.mark.skipif("DYNACERT_DATA" not in os.environ, reason="external cubic families")
def test_moving_and_split_replays():
    root = Path(os.environ["DYNACERT_DATA"])
    for folder, method, names in [
        ("h3-ruptures-mixtes", "polycycle_breaks",
         "cinq trois-cotes identite dissipatif orientation hamiltonien quatre-traces rotation"),
        ("h3-repere-mobile", "cubic_frame", "q03-mobile q03-mixte q03-oblique q03-limite"),
        ("h3-repere-mobile", "cubic_two", "uniforme anisotrope fixe refus"),
    ]:
        for name in names.split():
            path = root / folder
            args = json.loads((path / (name + ".json")).read_text())
            saved = json.loads((path / "rust" / (name + ".json")).read_text())
            if method == "cubic_frame":
                assert dynacert.call(method, args)["proved"] == saved["proved"]
                args["frame"] = saved["frame"]
                saved.pop("lp")
            assert dynacert.call(method, args) == saved
