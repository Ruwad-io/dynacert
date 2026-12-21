"""Replay certificates through the dictionary and JSON façades."""
import json
import unittest

import dynacert


class RuleEscape(unittest.TestCase):
    def replay(self, data):
        ans = dynacert.call("rule_escape", data)
        self.assertEqual(ans, json.loads(dynacert.call("rule_escape", json.dumps(data))))
        self.assertEqual(ans, dynacert.call("rule_escape", {**data, "certificate": ans["certificate"]}))
        return ans

    def test_return_to_start(self):
        ans = self.replay({"rules": [[[2], [0, 1]], [[2], [0, 2]], []]})
        self.assertEqual(ans["certificate"], {"ranks": [2, 1, 0], "mean": ["6", "4", "0"]})
        self.assertEqual(ans["coefficient"], "6")
        ans = self.replay({"rules": [[{"premises": [0, 1], "weights": ["2/5", "3/5"]}], []]})
        self.assertEqual(ans["coefficient"], "5/3")

    def test_support_and_positive_trap(self):
        ans = self.replay({"rules": [[[1]], [[0], [1]], []]})
        self.assertEqual(ans["verdict"], "false")
        self.assertEqual(ans["support"], [0, 1])
        ans = self.replay({"rules": [[{"premises": [0, 1], "weights": [1, 0]}], []]})
        self.assertEqual(ans["verdict"], "proved")
        self.assertIsNone(ans["coefficient"])
        self.assertEqual(ans["certificate"]["trap"], [0])

    def test_refusals(self):
        for data in [{"rules": []}, {"rules": [[[]]]}, {"rules": [[[1]]]},
                     {"rules": [[[0, 1]], []], "certificate": {"ranks": [1, 0], "trap": [0]}},
                     {"rules": [[[0, 1]], []], "certificate": {"ranks": [1, 0], "mean": [1, 0]}}]:
            with self.assertRaises(ValueError):
                dynacert.call("rule_escape", data)
