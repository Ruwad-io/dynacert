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
