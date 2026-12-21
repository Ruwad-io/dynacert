"""Replay certificates for unbounded stack reachability through PyO3."""
import json
import unittest

import dynacert


class StackSafety(unittest.TestCase):
    def run_both(self, data):
        answer = dynacert.call("stack_safety", data)
        self.assertEqual(answer, json.loads(dynacert.call("stack_safety", json.dumps(data))))
        self.assertEqual(answer, dynacert.call("stack_safety", {**data, "certificate": answer["certificate"]}))
        return answer

    def test_exact_and_projected(self):
        data = {"states": ["s", "alarm"], "initial": 0, "bad": 1,
                "alphabet": ["a", "z"], "stacks": [[0], []],
                "moves": [{"from": 0, "to": 0, "stack": 0, "pop": 0, "push": [0, 0]},
                          {"from": 0, "to": 1, "stack": 0, "pop": 1, "push": []}]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "proved")
        self.assertTrue(out["exact_projection"])
        self.assertEqual(self.run_both({**data, "watch": 1})["verdict"], "not concluded")
        with self.assertRaises(ValueError):
            dynacert.call("stack_safety", {**data, "certificate": {"closed": []}})
        data["moves"][0]["push"] = []
        data["stacks"][0].append(1)
        self.assertEqual(self.run_both(data)["verdict"], "false")

    def test_nondeterminism_and_refusal(self):
        data = {"states": ["s", "alarm"], "initial": 0, "bad": 1,
                "alphabet": ["a"], "stacks": [[0]],
                "moves": [{"from": 0, "to": 0, "stack": 0, "pop": 0, "push": [0]},
                          {"from": 0, "to": 1, "stack": 0, "pop": 0, "push": []}]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "false")
        self.assertEqual(out["certificate"], {"derived": [[0, 0, 1, 1]]})
        with self.assertRaises(ValueError):
            dynacert.call("stack_safety", {**data, "certificate": {"derived": [[0, 0, 1, 0]]}})
