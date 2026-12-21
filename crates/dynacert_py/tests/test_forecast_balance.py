"""PyO3 facade checks of finite forecasts, priorities, and replay."""
import json
import unittest

import dynacert


class ForecastBalance(unittest.TestCase):
    def run_both(self, data):
        answer = dynacert.call("forecast_balance", data)
        self.assertEqual(answer, json.loads(dynacert.call("forecast_balance", json.dumps(data))))
        self.assertEqual(answer, dynacert.call("forecast_balance", {**data, "certificate": answer["certificate"]}))
        return answer

    def test_exact_and_false(self):
        case = {"tests": ["0000"]}
        out = self.run_both(case)
        self.assertEqual(out["certificate"], {"word": "0101"})
        self.assertEqual(out["final_numerator"], "738")
        bad = self.run_both({**case, "certificate": {"word": "0000"}})
        self.assertEqual(bad["verdict"], "false")
        self.assertEqual(bad["final_numerator"], "6114")

    def test_priority_and_machine(self):
        machine = {"initial": 0, "outputs": ["?1011", "?01?0"], "next": [[0, 1], [0, 1]]}
        out = self.run_both({"tests": [machine, "00000"], "priority": [0, 1]})
        self.assertEqual(out["forced"], [{"step": 0, "test": 1}, {"step": 1, "test": 0}])
        self.assertEqual(out["verdict"], "proved")
        for case in [{"tests": ["0"], "priority": [5]}, {"tests": ["0?","??1"]}]:
            with self.assertRaises(ValueError):
                dynacert.call("forecast_balance", case)

    def test_profiles(self):
        profile = {"initial": 0, "outputs": [[9] * 6, [8] * 6], "next": [[0, 1], [0, 1]]}
        case = {"profiles": [profile, [7] * 6]}
        self.assertEqual(self.run_both(case)["verdict"], "proved")
        ans = self.run_both({**case, "certificate": {"word": "110101"}})
        self.assertEqual(ans["profiles"], [
            {"distinct": 2, "pure_covered": 3, "imbalance_l1": 4, "perfect_limit": 7},
            {"distinct": 1, "pure_covered": 0, "imbalance_l1": 2, "perfect_limit": 5},
        ])
        self.assertEqual(self.run_both({"profiles": [[7] * 8], "certificate": {"word": "0"*8}})["verdict"], "false")
        for malformed in [{"profiles": [[]]}, {"profiles": [[1]], "priority": [0]},
                          {"profiles": [[0, -1]]}, {"profiles": [[7]], "tests": ["11"]}]:
            with self.assertRaises(ValueError):
                dynacert.call("forecast_balance", malformed)
