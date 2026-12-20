"""Replay the Rust examples through both PyO3 formats."""
import json
import unittest

import dynacert


class WordFactors(unittest.TestCase):
    def test_examples(self):
        long_word = "0000001000011000101000111001001011001101001111010101110110111111"
        periodic = {"length": 8, "window": 5, "distinct_factors": 2, "allowance": 4,
                    "factor_deficit": 2, "grammar_lower_bound": 5}
        for data, expected in [
            ({"word": long_word, "max_rules": 8},
             {"verdict": "proved", "length": 64, "window": 9, "distinct_factors": 56,
              "allowance": 22, "factor_deficit": 0, "grammar_lower_bound": 9, "counterexample_rules": None}),
            ({"word": "01010101", "max_rules": 5},
             {**periodic, "verdict": "not concluded", "counterexample_rules": None}),
            ({"word": "01010101", "max_rules": 5, "grammar": ["0", "1", [0, 1], [2, 2], [3, 3]]},
             {**periodic, "verdict": "false", "counterexample_rules": 5}),
        ]:
            self.assertEqual(dynacert.call("word_factors", data), expected)
            self.assertEqual(json.loads(dynacert.call("word_factors", json.dumps(data))), expected)

    def test_refusal(self):
        with self.assertRaises(ValueError):
            dynacert.call("word_factors", {"word": "01", "max_rules": 2, "grammar": ["0", [0, 1]]})
