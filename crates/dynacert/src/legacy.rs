//! Transition layer: French names from before the English rename (2026-12-20).
//!
//! Inputs written with the old French command names, JSON keys or enum values are still accepted: `normalize`
//! rewrites them to the English names before parsing. Outputs are always English. This module will be removed
//! once every stored input and every caller uses the English names.
use serde_json::{Map, Value};

/// Old command name -> new command name.
pub const COMMAND_ALIASES: &[(&str, &str)] = &[
    ("verif", "verify"),
    ("tranche", "slice"),
    ("graphe", "graph"),
    ("plage", "param_range"),
    ("escalier", "staircase"),
    ("degenere", "degenerate"),
    ("echelle", "scale"),
    ("recollement", "gluing"),
    ("temoin", "witness"),
    ("retour", "return_map"),
    ("cones_torsion", "twist_cones"),
];

/// Old JSON key -> new JSON key.
pub const KEY_ALIASES: &[(&str, &str)] = &[
    ("de", "from"),
    ("H1_rang_libre", "H1_free_rank"),
    ("H2_rang", "H2_rank"),
    ("adjacence", "adjacency"),
    ("analyse", "analysis"),
    ("anneau", "ring"),
    ("arete", "edge"),
    ("aretes", "edges"),
    ("aretes_en_defaut", "failing_edges"),
    ("arret", "stop"),
    ("attendu", "expected"),
    ("aucun", "none"),
    ("bande_b", "band_b"),
    ("bande_d", "band_r"),
    ("bande_g", "band_l"),
    ("bande_h", "band_t"),
    ("bits_arrondi", "rounding_bits"),
    ("bloc", "block"),
    ("boite_k", "box_k"),
    ("boites", "boxes"),
    ("borne", "bound"),
    ("borne_a", "bound_a"),
    ("borne_hors_trou", "bound_outside_hole"),
    ("borne_nid", "nest_bound"),
    ("borne_retenue", "bound_used"),
    ("carte", "chart"),
    ("cartes", "charts"),
    ("cartes_non_prouvees", "unproved_charts"),
    ("cellule", "cell"),
    ("cellules", "cells"),
    ("cellules_exactes", "exact_cells"),
    ("cellules_intervalles", "interval_cells"),
    ("centre", "center"),
    ("centres_2p10", "centers_2p10"),
    ("certifié", "certified"),
    ("champ", "field"),
    ("coins", "corners"),
    ("composantes", "components"),
    ("compte", "count"),
    ("compte_total", "total_count"),
    ("contractant", "contracting"),
    ("couvre", "covers"),
    ("cycles_simples", "simple_cycles"),
    ("defaut", "defect"),
    ("defauts", "defects"),
    ("degenere", "degenerate"),
    ("degeneres", "degenerate_cases"),
    ("dehors", "outside"),
    ("demi", "half"),
    ("det_I_moins_tA", "det_I_minus_tA"),
    ("det_I_moins_tMpm", "det_I_minus_tMpm"),
    ("deux_pi", "two_pi"),
    ("disj_en_defaut", "failing_disj"),
    ("disque", "disc"),
    ("doublements_max", "max_doublings"),
    ("dual_boite", "box_dual"),
    ("dual_interieur", "interior_dual"),
    ("dures", "hard"),
    ("dyadique", "dyadic"),
    ("echecs", "failures"),
    ("echelle", "scale"),
    ("elastique", "elastic"),
    ("encadrement", "enclosure"),
    ("enonce", "statement"),
    ("entrant", "entering"),
    ("entree", "input"),
    ("entropie_min", "min_entropy"),
    ("erreur", "error"),
    ("erreur_pi", "pi_error"),
    ("escalier", "staircase"),
    ("expansif", "expanding"),
    ("exposant", "exponent"),
    ("exposants", "exponents"),
    ("fausses", "false_count"),
    ("faux", "false"),
    ("forme", "form"),
    ("graphe", "graph"),
    ("hors_champ", "out_of_scope"),
    ("hypotheses_appelant", "caller_hypotheses"),
    ("inconnue", "unknown"),
    ("indice", "index"),
    ("indices_non_prouves", "unproved_indices"),
    ("infaisable", "infeasible"),
    ("intervalle", "interval"),
    ("issue", "outcome"),
    ("iterations_max", "max_iterations"),
    ("jonctions_en_defaut", "failing_junctions"),
    ("juge", "judge"),
    ("larg_min", "min_width"),
    ("lignes", "rows"),
    ("marches", "walks"),
    ("marge", "margin"),
    ("marge_min", "min_margin"),
    ("marge_principale", "principal_margin"),
    ("minorant", "lower_bound"),
    ("monomes", "monomials"),
    ("morceaux", "pieces"),
    ("moteur", "engine"),
    ("mur", "wall"),
    ("negatifs", "negatives"),
    ("noeuds", "nodes"),
    ("nom", "name"),
    ("noms", "names"),
    ("non_conclu", "not_concluded"),
    ("non_conclues", "not_concluded_count"),
    ("non_resolus", "unresolved"),
    ("n_cellules", "n_cells"),
    ("n_lignes", "n_rows"),
    ("ordre", "order"),
    ("ordre_du_groupe", "group_order"),
    ("paires", "pairs"),
    ("parallèle", "parallel"),
    ("passages_ko", "failing_passages"),
    ("passages_stats", "passage_stats"),
    ("pave", "box"),
    ("plage", "param_range"),
    ("poids", "weights"),
    ("polygone", "polygon"),
    ("positifs", "positives"),
    ("prof", "depth"),
    ("prof_exact", "exact_depth"),
    ("profondeur", "depth"),
    ("profondeur_max", "max_depth"),
    ("prouve", "proved"),
    ("prouvees", "proved_count"),
    ("prouvé", "proved"),
    ("pi_rationnel_erreur", "rational_pi_error"),
    ("r_retenu", "r_used"),
    ("raccords", "junctions"),
    ("raison", "reason"),
    ("rang_I_moins_Mpm", "rank_I_minus_Mpm"),
    ("rationnel", "rational"),
    ("rayon_spectral", "spectral_radius"),
    ("rayon_trou", "hole_radius"),
    ("recollement", "gluing"),
    ("refus", "refusal"),
    ("regles", "rules"),
    ("reste", "remainder"),
    ("reste_max", "max_remainder"),
    ("retour", "return_map"),
    ("secondes", "seconds"),
    ("secondes_serie", "series_seconds"),
    ("sens", "direction"),
    ("serie", "series"),
    ("seuil_defaut", "defect_threshold"),
    ("signe", "sign"),
    ("signe_hi", "sign_hi"),
    ("signe_lo", "sign_lo"),
    ("signes", "signs"),
    ("simplexe", "simplex"),
    ("sommets", "vertices"),
    ("sortant", "exiting"),
    ("sorte", "kind"),
    ("statut", "status"),
    ("systeme", "system"),
    ("taches", "tasks"),
    ("temoin", "witness"),
    ("termes", "terms"),
    ("tranche", "slice"),
    ("tranches", "slices"),
    ("tranches_en_defaut", "failing_slices"),
    ("tranches_ko", "failing_slices_ko"),
    ("tranches_testees", "slices_tested"),
    ("triviale", "trivial"),
    ("trou", "hole"),
    ("t_gele", "t_frozen"),
    ("valeur", "value"),
    ("valeur_centre", "center_value"),
    ("valeurs", "values"),
    ("verif", "verify"),
    ("vers", "to"),
    ("cones_torsion", "twist_cones"),
];

/// Old enum-like string value -> new value, only under the given (new) key. Values elsewhere (names chosen by the
/// user, such as zone names) are never translated.
pub const VALUE_ALIASES: &[(&str, &str, &str)] = &[
    ("mode", "intervalle", "interval"),
    ("form", "marge", "margin"),
    ("judge", "rationnel", "rational"),
    ("kind", "polygone", "polygon"),
];

fn lookup(table: &[(&'static str, &'static str)], s: &str) -> Option<&'static str> {
    table.iter().find(|(old, _)| *old == s).map(|(_, new)| *new)
}

/// English command name for `name` (unchanged if it is not an old name).
pub fn command(name: &str) -> &str {
    lookup(COMMAND_ALIASES, name).unwrap_or(name)
}

/// English value of an enum-like string found under `key` (unchanged if it is not an old value).
pub fn value<'a>(key: &str, s: &'a str) -> &'a str {
    VALUE_ALIASES.iter().find(|(k, old, _)| *k == key && *old == s).map_or(s, |(_, _, new)| *new)
}

/// Rewrite old keys, and old enum values under their key, to English, recursively. A key whose English name is also present is dropped
/// (the English one wins).
pub fn normalize(v: &Value) -> Value {
    match v {
        Value::Object(o) => {
            let mut out = Map::new();
            for (k, x) in o {
                let nk = lookup(KEY_ALIASES, k).unwrap_or(k);
                if nk != k && o.contains_key(nk) {
                    continue;
                }
                let nx = match x {
                    Value::String(v) => Value::String(value(nk, v).to_string()),
                    _ => normalize(x),
                };
                out.insert(nk.to_string(), nx);
            }
            Value::Object(out)
        }
        Value::Array(a) => Value::Array(a.iter().map(normalize).collect()),
        _ => v.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn old_keys_values_and_commands_are_translated() {
        let v = normalize(&json!({"n_lignes": 3, "forme": "marge", "prof": 2, "x": [{"sommets": 1}]}));
        assert_eq!(v, json!({"n_rows": 3, "form": "margin", "depth": 2, "x": [{"vertices": 1}]}));
        // a user-chosen name equal to an old value is not translated
        assert_eq!(normalize(&json!({"nom": "marge"})), json!({"name": "marge"}));
        assert_eq!(normalize(&json!({"sorte": "polygone"})), json!({"kind": "polygon"}));
        assert_eq!(command("verif"), "verify");
        assert_eq!(command("lp"), "lp");
    }
}
