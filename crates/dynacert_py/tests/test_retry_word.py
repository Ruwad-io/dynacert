"""Use the Rust judge through the two Python façades."""
import json
import unittest

import dynacert


class RetryWord(unittest.TestCase):
    def replay(self, data):
        ans = dynacert.call("retry_word", data)
        self.assertEqual(ans, json.loads(dynacert.call("retry_word", json.dumps(data))))
        self.assertEqual(ans, dynacert.call("retry_word", {**data, "certificate": ans["certificate"]}))
        return ans

    def test_conditioned_start_states(self):
        model = {"states": [[[0, 0, "1/4"], [0, 1, "1/4"], [1, 0, "1/2"]],
                            [[1, 0, "1/4"], [1, 1, "3/4"]]], "limit": "1/2"}
        aut = {"initial": 0, "next": [[0, 1], [1, 0]], "labels": [0, 1]}
        ans = self.replay({"pattern": "01?", "controllers": [model], "automaton": aut})
        self.assertEqual(ans["controllers"][0]["probabilities"], ["3/32", "0"])
        self.assertEqual(ans["expected_attempts_at_least"], "32/3")
        ans = self.replay({"pattern": "011", "controllers": [model], "automaton": aut})
        self.assertEqual(ans["verdict"], "false")

    def test_missing_word_and_inconclusive_search(self):
        controller = {"states": [[[0, 0, 1]]], "limit": "1/3"}
        data = {"pattern": "?", "controllers": [controller]}
        self.assertEqual(dynacert.call("retry_word", data)["verdict"], "not_concluded")
        ans = self.replay({**data, "certificate": {"word": "1"}})
        self.assertIsNone(ans["expected_attempts_at_least"])
        with self.assertRaises(ValueError):
            dynacert.call("retry_word", {**data, "certificate": {"word": "0"}})
        with self.assertRaises(ValueError):
            dynacert.call("retry_word", {**data, "controllers": [{**controller, "starts": [1]}]})
