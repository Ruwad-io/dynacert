"""The Rust judge checks either witness through both PyO3 formats."""
import json
import unittest

import dynacert


class LocalRepair(unittest.TestCase):
    def test_triangle(self):
        bags = [{"variables": [], "loss": [1]}]
        for pair in [[0, 1], [1, 2], [2, 0]]:
            bags.append({"variables": pair, "defect": [1, 0, 0, 1]})
        data = {"factor": 1, "bags": bags}
        for verdict in ["false", "proved"]:
            result = dynacert.call("local_repair", data)
            self.assertEqual(result["verdict"], verdict)
            again = dict(data, certificate=result["certificate"])
            self.assertEqual(dynacert.call("local_repair", again), result)
            self.assertEqual(json.loads(dynacert.call("local_repair", json.dumps(again))), result)
            bags.append({"variables": [2, 1, 0], "loss": [0] * 8})

    def test_signed_transfers(self):
        data = {"factor": "1/3", "bags": [
            {"variables": [8], "loss": [0, "1/3"]},
            {"variables": [8], "defect": [0, 1]},
        ]}
        proof = {"transfers": [-1, "1/3"]}
        result = dynacert.call("local_repair", dict(data, certificate=proof))
        self.assertEqual(result["verdict"], "proved")
        self.assertEqual(result["slack"], "0")
        with self.assertRaises(ValueError):
            dynacert.call("local_repair", dict(data, certificate={"transfers": [0, "1/2"]}))
        with self.assertRaises(ValueError):
            dynacert.call("local_repair", dict(data, certificate={"laws": [[0, 1], [1, 0]]}))
