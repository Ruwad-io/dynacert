"""Facade only. Replay the same cases as the Rust integration test."""
import json
import unittest

import dynacert


class RoundTrip(unittest.TestCase):
    def test_exact_replay(self):
        for data, expected in [
            ({"forward": [[2, 1, 3], [0, 1, -1]], "reverse": [["1/2", "-1/2", -2], [0, 1, 1]]},
             {"verdict": "proved", "dimension": 2, "iterations": "all_nonnegative"}),
            ({"forward": [[2, 0]], "reverse": [["1/3", 0]]},
             {"verdict": "false", "iterations": 1, "input": [1], "rational_output": ["2/3"]}),
        ]:
            self.assertEqual(dynacert.call("affine_roundtrip", data), expected)
            self.assertEqual(json.loads(dynacert.call("affine_roundtrip", json.dumps(data))), expected)

    def test_domain(self):
        with self.assertRaises(ValueError):
            dynacert.call("affine_roundtrip", {"forward": [["1/2", 0]], "reverse": [[2, 0]]})
