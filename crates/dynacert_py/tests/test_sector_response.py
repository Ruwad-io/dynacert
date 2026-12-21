"""PyO3 facade checks of a conditional comparison certificate."""
import dynacert


def test_response():
    d = dict(task="search", original="76/1000", added="62/1000", coupling="37/1000",
             force_squared="557/1000", radius="968503/100000")
    r = dynacert.call("sector_response", d)
    assert r["verdict"] == "below"
    d.update(task="verify", certificate=r["certificate"])
    assert dynacert.call("sector_response", d) == r
    d["certificate"]["multiplier"] = "1"
    assert dynacert.call("sector_response", d)["verdict"] == "inconclusive"
