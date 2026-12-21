"""Exact price and conversion certificates through the shared Rust API."""
import json
import unittest

import dynacert


class PriorityCapacity(unittest.TestCase):
    def test_listed(self):
        data = {"bounds": [2, 3, 5, 7], "supports": [[0, 1, 3], [0, 2], [2, 3]]}
        result = dynacert.call("priority_capacity", data)
        self.assertEqual(result["capacity"], "105")
        self.assertEqual(result["exchanges"], ["2", "0", "15"])
        again = dict(data, certificate=result["certificate"])
        self.assertEqual(result, dynacert.call("priority_capacity", again))
        self.assertEqual(result, json.loads(dynacert.call("priority_capacity", json.dumps(again))))
        again["certificate"]["steps"][0] = 0
        with self.assertRaises(ValueError):
            dynacert.call("priority_capacity", again)

    def test_shared_factor(self):
        data = {"factor": {"width": 3, "bounds": [1] * 4}, "bags": [
            {"variables": [0], "defect": [0, 1]},
            {"variables": [0], "loss": [0, 6]},
        ]}
        proof = dynacert.call("priority_capacity", data["factor"])
        self.assertEqual(proof["capacity"], "6")
        data["factor"]["certificate"] = proof["certificate"]
        self.assertEqual(dynacert.call("local_repair", data)["verdict"], "proved")
        data["factor"]["certificate"]["prices"][-1] = "0"
        with self.assertRaises(ValueError):
            dynacert.call("local_repair", data)
