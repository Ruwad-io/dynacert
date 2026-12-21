"""Use the same compressed stack certificate in both PyO3 formats."""
import json
import unittest

import dynacert


class StackTrace(unittest.TestCase):
    def run_both(self, data):
        answer = dynacert.call("stack_trace", data)
        self.assertEqual(answer, json.loads(dynacert.call("stack_trace", json.dumps(data))))
        return answer

    def test_stack_growth(self):
        data = {"states": ["grow", "alarm"], "initial": 0, "bad": 1,
                "alphabet": ["a"], "stacks": [[0]],
                "moves": [{"from": 0, "to": 0, "stack": 0, "pop": 0, "push": [0, 0]}],
                "horizon": str(2**200), "certificate": [0] + [[i, i] for i in range(200)]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "proved")
        self.assertEqual(out["heights"], [str(2**200 + 1)])
        self.assertEqual(out, self.run_both({**data, "certificate": out["certificate"]}))
        data["horizon"] = str(2**200 + 1)
        self.assertEqual(self.run_both(data)["verdict"], "not concluded")

    def test_alternate_parses(self):
        data = {"states": ["send", "read", "alarm"], "initial": 0, "bad": 2,
                "alphabet": ["a", "b"], "stacks": [[0]],
                "moves": [{"from": 0, "to": 1, "stack": 0, "pop": 0, "push": [0, 1, 0, 1, 0]},
                          {"from": 1, "to": 1, "stack": 0, "pop": 0, "push": []},
                          {"from": 1, "to": 1, "stack": 0, "pop": 1, "push": []}],
                "horizon": 6, "certificate": [0, 1, 2, [2, 1], [3, 3], [1, 4], [0, 5]]}
        self.assertEqual(self.run_both(data)["verdict"], "proved")
        data["moves"][0]["push"][2] = 1
        with self.assertRaises(ValueError):
            dynacert.call("stack_trace", data)

    def test_early_alarm(self):
        data = {"states": ["s", "alarm"], "initial": 0, "bad": 1,
                "alphabet": ["z"], "stacks": [[0], []],
                "moves": [{"from": 0, "to": 1, "stack": 0, "pop": 0, "push": []}],
                "horizon": 10, "certificate": [0]}
        self.assertEqual(self.run_both(data)["verdict"], "false")
        data["certificate"] = [[0, 0]]
        with self.assertRaises(ValueError):
            dynacert.call("stack_trace", data)

    def test_find_then_replay(self):
        data = {"states": ["send", "read", "alarm"], "initial": 0, "bad": 2,
                "alphabet": ["a"], "stacks": [[0], [0]],
                "moves": [{"from": 0, "to": 1, "stack": 0, "pop": 0, "push": [0, 0]},
                          {"from": 1, "to": 0, "stack": 1, "pop": 0, "push": [0, 0]}],
                "horizon": str(2**90 + 5)}
        found = self.run_both(data)
        self.assertEqual(found["verdict"], "proved")
        self.assertEqual(found.pop("search")["phrases"], 3)
        self.assertEqual(self.run_both({**data, "certificate": found["certificate"]}), found)
        partial = self.run_both({**data, "max_phrases": 2})
        self.assertEqual(partial["verdict"], "not concluded")
        self.assertEqual(partial["steps"], "2")
        with self.assertRaises(ValueError):
            dynacert.call("stack_trace", {**data, "certificate": [], "max_phrases": 1})
