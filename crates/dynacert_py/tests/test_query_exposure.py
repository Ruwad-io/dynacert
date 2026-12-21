"""Replay the Rust checker through the PyO3 dictionary and JSON interfaces."""
import json
import unittest

import dynacert


class QueryExposure(unittest.TestCase):
    def replay(self, data):
        answer = dynacert.call("query_exposure", data)
        self.assertEqual(answer, json.loads(dynacert.call("query_exposure", json.dumps(data))))
        self.assertEqual(answer, dynacert.call("query_exposure", {**data, "certificate": answer["certificate"]}))
        return answer

    def test_choices_and_unselected_error(self):
        data = {"table": ["010", "11"], "claims": [
            {"row": 0, "value": 1, "reads": [[0, 0, 0], [1, 1, 1], [1, 1, 1]]},
            {"row": 0, "value": 1, "reads": [[0, 1, 1], [0, 2, 0]]},
            {"row": 1, "value": 0, "reads": []},
            {"row": 0, "value": 0, "reads": [[1, 0, 0]]},
        ]}
        best = self.replay(data)
        self.assertEqual(best["exposure"], "11/6")
        self.assertEqual(best["certificate"]["choices"], [[1, 0, 0], [2, 2]])
        data["certificate"] = {"choices": [[None, 0, 0], [None, None]]}
        self.assertEqual(self.replay(data)["exposure"], "1/2")
        data["claims"][3]["reads"] = []
        bad = self.replay(data)
        self.assertEqual(bad["verdict"], "false")
        self.assertEqual(bad["counterexample"]["claim"], 3)

    def test_automaton_and_bad_indices(self):
        data = {"table": ["0010"], "claims": [{"row": 0, "value": 5, "reads": []}],
                "automaton": {"initial": 0, "next": [[0, 1], [1, 1]], "labels": [2, 5]}}
        best = self.replay(data)
        self.assertEqual(best["exposure"], "1/4")
        self.assertEqual(best["certificate"]["choices"], [[None, None, 0, None]])
        for update in [{"table": ["2"]}, {"automaton": None}, {"certificate": {"choices": [[1]]}},
                       {"claims": [{"row": 0, "value": 5, "reads": [[0, 0, 0], [0, 0, 1]]}]}]:
            with self.assertRaises(ValueError):
                dynacert.call("query_exposure", {**data, **update})
