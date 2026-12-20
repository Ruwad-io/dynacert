# Architecture de gnoyau

## 1. Couches

```
 façades      binaires g* (enveloppes de 10 lignes)      Python gnoyau_py (appeler, commandes)
                         \                                 /
 interface                 api::appeler(nom, JSON) -> JSON      entree (lecture JSON commune)
                                       |
 certificats   tranche  tranche_u  graphe  plage  dulac  degenere  nonexistence  regimes  analyse
               persistance  cones_*  fourier  mh_flot  seuils_edp  echelle  recollement  temoin  lean_emul
                                       |
 recherche     lp (HiGHS par défaut, Clarabel)          flot (intégrateur de Taylor validé)
 (ne prouve rien)                      |
 juges         bernstein   verdict (trois issues)   simplexe
                                       |
 socle         arith (Iv : f64 à arrondi dirigé ; Q : rationnels GMP)   poly   algebre
```

Une couche n'appelle que les couches en dessous d'elle. Les modules de recherche proposent ; les juges
prouvent. Un résultat « prouvé » passe toujours par un juge exact ou à arrondi dirigé.

## 2. Règles

1. **Un seul endroit par fonction.** Une arithmétique, un juge de signe, un LP, un intégrateur. Pas de copie.
2. **Zéro réglage.** Un paramètre interne (profondeur, marge, rayon, degré) suit une règle fixe (`Regles::defaut()`
   dans chaque module) et le rapport rend la valeur retenue. Il n'est jamais lu dans l'entrée de l'utilisateur sans
   valeur par défaut écrite.
3. **Solveurs existants seulement.** HiGHS et Clarabel sont appelés, jamais réécrits. Une lenteur se traite par un
   meilleur solveur, un départ à chaud ou un problème plus petit.
4. **Bibliothèques connues d'abord** : rug (GMP, MPFR), rayon, serde_json, HiGHS, Clarabel ; nalgebra ou faer pour
   l'algèbre linéaire dense.
5. **Trois issues.** Un juge rend « prouvé », « non conclu » ou « faux » (avec un témoin exact). Une entrée
   illisible est refusée (`Err`, `ValueError`), jamais acceptée par défaut.
6. **Remplacement après comparaison.** Un module ne remplace un ancien que si les sorties sont identiques sur des
   entrées réelles ; le test de comparaison reste dans `tests/`.

## 3. Ajouter une commande

1. Écrire le module dans `crates/gnoyau/src/<nom>.rs`, avec `Regles::defaut()` et une fonction
   `appeler_json(&Value) -> Result<Value, String>`.
2. Ajouter une ligne dans `api::COMMANDES` et une branche dans `api::appeler`.
3. Ajouter `crates/gnoyau/tests/<nom>.rs` : au moins un cas prouvé, un cas refusé, et un cas de non-régression.
4. Si un binaire est utile, l'écrire comme enveloppe de `api::appeler` (voir `src/bin/gplage.rs`).

La façade Python n'a rien à changer : `gnoyau_py.appeler("<nom>", json)` marche dès l'étape 2.

## 4. Tests

- `crates/gnoyau/tests/*.rs` : tests d'intégration par module ; données dans `tests/donnees/` (petites, publiables).
- Tests sur données externes : ils lisent le dossier donné par `GNOYAU_PISTES` et sont sautés s'il est absent.
- `crates/gnoyau_py/tests/` : tests Python de la façade (pytest).
- `crates/gnoyau/benches/` : médianes de temps, sans dépendance externe.
