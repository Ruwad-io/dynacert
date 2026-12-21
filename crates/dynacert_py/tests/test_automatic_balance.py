"""The Rust checker verifies all positive lengths and replays one failing name."""
import json
import unittest

import dynacert


def example():
    # The first variable must equal 1 on tuples starting with column 0,
    # and 0 on tuples starting with column 2. Those tuples can share it.
    system = {
        "initial": 0,
        "next": [[1, 3, 2, 3], [1] * 4, [2] * 4, [3] * 4],
        "forbidden": ["0000", "1010", "0101", "0000"],
    }
    nodes = [{"edges": [[0, 1, 0, "11", "00"], [1, 2, 2, "00", "00"]]}]
    for i in [1, 2]:
        nodes.append({
            "edges": [[0, i, 0, "11", "00"], [1, i, 2, "00", "00"]],
            "groups": [[i - 1]],
        })
    pair = {"positive": [0], "negative": [0], "weights": [0, 1]}
    proof = {"initial": 0, "pairs": [pair], "nodes": nodes}
    return {"length": "all", "system": system, "certificate": proof}


class AutomaticBalance(unittest.TestCase):
    def test_positive_lengths(self):
        data = example()
        for length in ["all", "1", "1" * 2048]:
            data["length"] = length
            ans = dynacert.call("automatic_balance", data)
            self.assertEqual(ans["verdict"], "proved")
            self.assertEqual(ans["property"], "no_global_assignment")
            self.assertEqual(ans, json.loads(dynacert.call("automatic_balance", json.dumps(data))))

    def test_single_name_challenge(self):
        data = example()
        data["system"]["forbidden"][1] = "0000"
        ans = dynacert.call("automatic_balance", data)
        self.assertEqual(ans["verdict"], "not_concluded")
        self.assertEqual(ans["issue"]["kind"], "balance")
        self.assertEqual(ans, dynacert.call("automatic_balance", dict(data, challenge=ans["challenge"])))
        with self.assertRaises(ValueError):
            dynacert.call("automatic_balance", dict(data, challenge="1"))
        with self.assertRaises(ValueError):
            dynacert.call("automatic_balance", dict(data, length=0))
