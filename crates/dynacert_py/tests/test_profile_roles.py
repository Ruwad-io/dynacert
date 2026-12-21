"""Replay certificates through both PyO3 formats. All search is in Rust."""
import json
import unittest

import dynacert


class ProfileRoles(unittest.TestCase):
    def run_both(self, data):
        out = dynacert.call("profile_roles", data)
        self.assertEqual(out, json.loads(dynacert.call("profile_roles", json.dumps(data))))
        return out

    def test_partial_coloring(self):
        data = {"points": list("abcde"), "arity": 2, "colors": 2,
                "observations": [{"tuple": [i, i + 1], "color": i // 2} for i in range(4)]}
        query = self.run_both(data)
        self.assertEqual(query, {"verdict": "not concluded", "threshold": 5,
                                 "next": [0, 2], "certificate": None})
        data["observations"].append({"tuple": query["next"], "color": 0})
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "proved")
        proof = out["certificate"]
        self.assertEqual(proof, {"point": 1, "color": 0, "tuples": [[1, 2], [0, 1], [0, 2]]})
        self.assertEqual(out, self.run_both({**data, "certificate": proof}))
        proof["point"] = 2
        with self.assertRaises(ValueError):
            dynacert.call("profile_roles", {**data, "certificate": proof})

    def test_complete_table(self):
        data = {"points": list("abc"), "arity": 2, "colors": 2, "observations": [
            {"tuple": [0, 1], "color": 0}, {"tuple": [1, 2], "color": 0},
            {"tuple": [0, 2], "color": 1}]}
        out = self.run_both(data)
        self.assertEqual(out["verdict"], "false")
        data["certificate"] = out["certificate"]
        self.assertEqual(out, self.run_both(data))
        data["observations"].pop()
        with self.assertRaises(ValueError):
            dynacert.call("profile_roles", data)
