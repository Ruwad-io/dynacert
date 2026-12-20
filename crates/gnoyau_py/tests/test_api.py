"""Tests de la façade Python : JSON en entrée, JSON en sortie, refus = ValueError."""
import json

import pytest

import gnoyau_py

LP = {
    "n_lignes": 3,
    "n_base": 2,
    "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
    "psi": [0.0, 0.0, 0.0],
    "c": 0.0,
    "forme": "marge",
}


def test_commandes():
    c = gnoyau_py.commandes()
    assert "lp" in c and "verif" in c
    assert len(c) == len(set(c))


def test_commande_inconnue_refusee():
    with pytest.raises(ValueError, match="commande inconnue"):
        gnoyau_py.appeler("inconnue", "{}")


def test_json_illisible_refuse():
    with pytest.raises(ValueError):
        gnoyau_py.appeler("lp", "{pas du json")


def test_lp_rend_un_dual():
    r = json.loads(gnoyau_py.appeler("lp", json.dumps(LP)))
    assert len(r["dual"]) == 3
    assert all(y >= -1e-9 for y in r["dual"])
