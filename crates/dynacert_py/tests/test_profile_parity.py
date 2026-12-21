"""PyO3 facade checks of signed differences and replay."""
import json
import unittest

import dynacert


class ProfileParity(unittest.TestCase):
    def run_both(self, data):
        answer = dynacert.call("profile_parity", data)
        self.assertEqual(answer, json.loads(dynacert.call("profile_parity", json.dumps(data))))
        self.assertEqual(answer, dynacert.call("profile_parity", {**data, "certificate": answer["certificate"]}))
        return answer

    def test_tight_and_false(self):
        data = {"index_bits": 3, "answer_bits": 1, "tests": ["10101001"]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "proved")
        self.assertEqual(out["left"], out["right"])
        data["tests"] = ["10101010"]
        self.assertEqual(self.run_both(data)["certificate"], {"index": 2})
        failure = self.run_both({**data, "certificate": {"index": 1}})
        self.assertEqual(failure["verdict"], "false")
        self.assertEqual(failure["differences"][0]["numerator"], "-4")

    def test_joint_and_refuse(self):
        data = {"index_bits": 2, "answer_bits": 2, "tests": ["01010101", "11111111"]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "proved")
        self.assertEqual(out["differences"][1]["numerator"], "0")
        with self.assertRaises(ValueError):
            dynacert.call("profile_parity", {**data, "tests": ["x"]})
        with self.assertRaises(ValueError):
            dynacert.call("profile_parity", {**data, "certificate": {"index": 4}})
