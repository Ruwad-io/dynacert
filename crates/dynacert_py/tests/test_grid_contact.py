"""PyO3 facade only. The Rust kernel computes and checks every rank."""
import json
import unittest

import dynacert


class GridContact(unittest.TestCase):
    def test_equal_laws_then_contrast(self):
        axis = {"size": 3, "local_terms": 1, "core": 1, "terms": 1}
        data = {"axes": [axis, axis], "points": [[0, 0], [1, 0], [0, 1]]}
        before = dynacert.call("grid_contact", data)
        self.assertEqual(before["verdict"], "proved")
        self.assertEqual(before, dynacert.call("grid_contact", {**data, "certificate": before["certificate"]}))
        data["points"].append([1, 1])
        ans = dynacert.call("grid_contact", data)
        self.assertEqual(ans, json.loads(dynacert.call("grid_contact", json.dumps(data))))
        self.assertEqual(ans, dynacert.call("grid_contact", {**data, "certificate": ans["certificate"]}))
        self.assertEqual(ans["verdict"], "false")
        self.assertEqual(ans["prefix_information"], [0, 0, 0, 1])
        self.assertEqual(ans["contrast"]["weights"], [1, 2305843009213693950, 2305843009213693950, 1])
        self.assertEqual(ans["repair_factor"], "9")

    def test_wrong_basis(self):
        axis = {"size": 3, "local_terms": 1, "core": 1, "terms": 1}
        data = {"axes": [axis], "points": [[0], [1]]}
        cert = dynacert.call("grid_contact", data)["certificate"]
        cert["local"] = {"indices": [], "transform": []}
        with self.assertRaises(ValueError):
            dynacert.call("grid_contact", {**data, "certificate": cert})
