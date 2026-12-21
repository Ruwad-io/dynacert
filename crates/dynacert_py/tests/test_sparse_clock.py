"""PyO3 facade only. Construction and replay are performed by the Rust core."""
import json
import unittest

import dynacert


class SparseClock(unittest.TestCase):
    def test_reset_and_next(self):
        data = {"columns": 5, "remaining": "10"}
        ans = dynacert.call("sparse_clock", data)
        self.assertEqual(ans, json.loads(dynacert.call("sparse_clock", json.dumps(data))))
        self.assertEqual(ans["certificate"], {"positions": ["1", "3"], "reset": True})
        self.assertEqual(ans["next"], {"positions": ["0", "3"], "reset": False})
        self.assertEqual(ans, dynacert.call("sparse_clock", {**data, "certificate": ans["certificate"]}))
        with self.assertRaises(ValueError):
            dynacert.call("sparse_clock", {**data, "certificate": ans["next"]})

    def test_capacity(self):
        data = {"columns": "5", "remaining": 14}
        ans = dynacert.call("sparse_clock", data)
        self.assertEqual(ans["verdict"], "false")
        self.assertEqual(ans["maximum_rows"], "13")
        self.assertEqual(ans, dynacert.call("sparse_clock", {**data, "certificate": ans["certificate"]}))
