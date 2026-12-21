"""Replay a finite derivation and its cost through PyO3."""
import json
import unittest

import dynacert


class ProofBalance(unittest.TestCase):
    def run_both(self, data):
        answer = dynacert.call("proof_balance", data)
        self.assertEqual(answer, json.loads(dynacert.call("proof_balance", json.dumps(data))))
        return answer

    def test_fractional_demand(self):
        data = {"penalties": [9, 20, 20], "demand": [0, 0, "3/2"], "budget": "7/4",
                "rules": [{"conclusion": 0, "premises": [], "cost": "1/3"},
                          {"conclusion": 1, "premises": [0, 0], "cost": "1/6"},
                          {"conclusion": 2, "premises": [1, 0], "cost": 0},
                          {"conclusion": 0, "premises": [2], "cost": 0}]}
        result = self.run_both(data)
        self.assertEqual(result["verdict"], "proved")
        self.assertEqual(result["minimum"], "7/4")
        self.assertEqual(result["rule_mass"], ["9/2", "3/2", "3/2", "0"])
        data["certificate"] = result["certificate"]
        self.assertEqual(result, self.run_both(data))
        data["budget"] = 1
        self.assertEqual(self.run_both(data)["verdict"], "false")
        data["certificate"]["order"] = [0, 0, 2]
        with self.assertRaises(ValueError):
            dynacert.call("proof_balance", data)

    def test_self_reference(self):
        data = {"penalties": [3], "demand": [2],
                "rules": [{"conclusion": 0, "premises": [0], "cost": 0}]}
        out = self.run_both(data)
        self.assertEqual(out["minimum"], "6")
        self.assertEqual(out["unproved_mass"], ["2"])
        data["certificate"] = out["certificate"]
        self.assertEqual(self.run_both(data), out)
        data["certificate"]["choice"] = [0]
        with self.assertRaises(ValueError):
            dynacert.call("proof_balance", data)
