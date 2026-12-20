"""Exercise generation and replay through both PyO3 formats."""
import json
import unittest

import dynacert


class AutomatonTableau(unittest.TestCase):
    def replay(self, data):
        answer = dynacert.call("automaton_tableau", data)
        text = dynacert.call("automaton_tableau", json.dumps(data))
        self.assertEqual(json.loads(text), answer)
        return answer

    def test_linear_and_long_finite(self):
        task = self.replay({"mode": "linear", "coefficients": [1, 1, 0]})
        self.assertEqual(task["mode"], "check")
        self.assertEqual(task["rule"], [0, 0, 1, 1, 1, 1, 0, 0])
        report = self.replay(task)
        self.assertEqual(report["verdict"], "proved")
        self.assertEqual(report["scope"], {"min_time_bits": 0, "all_larger": True})
        cert = task["certificate"]
        cert["prefix"] = [cert["repeat"]] * 128
        cert["repeat"] = None
        task["forbidden"] = [1]
        report = self.replay(task)
        self.assertEqual(report["verdict"], "false")
        self.assertEqual(report["scope"], {"min_time_bits": 128, "all_larger": False})
        self.assertEqual(report["counterexample"]["address"]["site_binary"], "0" * 130)
        task["seed"] = 0
        report = self.replay(task)
        self.assertEqual(report["verdict"], "not concluded")
        self.assertEqual(report["certificate_error"]["kind"], "initial_condition")
        self.assertNotIn("counterexample", report)

    def test_refusal(self):
        task = self.replay({"mode": "linear", "coefficients": [0, 0, 1]})
        task["certificate"]["repeat"][7][0] = 8
        with self.assertRaises(ValueError):
            dynacert.call("automaton_tableau", task)
